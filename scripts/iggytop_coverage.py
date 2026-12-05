"""IggyTop-Abdeckung und Quellenzahl je Testrecord — ERGEBNIS: NEGATIV.

Aufruf:
    python3 scripts/iggytop_coverage.py <merged_airr_cells.json.gz> \\
        <test.csv> <out.csv>

Release pinnen (bimonatlich, hier geprueft):
    https://github.com/biocypher/iggytop/releases/download/
        data-2026.09.28.152145/merged_airr_cells.json.gz

**Join ueber `junction_aa`, nicht `cdr3_aa`.** IggyTop fuehrt beide: cdr3_aa
ohne flankierendes C/F, junction_aa mit. Unsere test.csv ist Junction-Format
("CASS...F"). Ueber cdr3_aa zu joinen gibt 0 % Abdeckung und damit einen
falschen Negativbefund aus dem richtigen Grund.

Abdeckung: wie viele unserer Testrecords stehen ausserhalb von VDJdb?

Kriterium VORAB (30.10.2026): liegt die Abdeckung der 602 privaten Records
mit mindestens einer NICHT-VDJdb-Quelle unter 10 %, wird die Spur ohne
Featurebau verworfen — dieselbe Konsequenz wie bei der PMID-Zaehlung.
"""
import csv, gzip, json, sys, collections

iggy, test = sys.argv[1], sys.argv[2]

with gzip.open(iggy, "rt") as fh:
    zellen = json.load(fh)["cells"]

# IggyTop: cdr3_aa ohne flankierendes C/F, junction_aa MIT. Unsere test.csv
# ist Junction-Format ("CASS...F"), also ueber junction_aa joinen.
paar_quellen = collections.defaultdict(set)   # (ja, jb, epitop) -> {DB}
paar_pmids   = collections.defaultdict(set)
kette_quellen = collections.defaultdict(set)  # (junction, locus, epitop) -> {DB}
for c in zellen:
    ep = (c.get("epitope_sequence") or "").strip().upper()
    if not ep:
        continue
    src = c.get("source") or "?"
    pmid = (c.get("PMID") or "").strip()
    j = {}
    for ch in c.get("chains") or []:
        loc = ch.get("locus")
        ja = (ch.get("junction_aa") or "").strip().upper()
        if loc in ("TRA", "TRB") and ja:
            j[loc] = ja
            kette_quellen[(ja, loc, ep)].add(src)
    if "TRA" in j and "TRB" in j:
        paar_quellen[(j["TRA"], j["TRB"], ep)].add(src)
        if pmid:
            paar_pmids[(j["TRA"], j["TRB"], ep)].add(pmid)

print(f"IggyTop: {len(zellen)} Zellen, {len(paar_quellen)} gepaarte "
      f"(TRA,TRB,Epitop)-Schluessel, {len(kette_quellen)} Einzelketten")
db = collections.Counter(s for v in paar_quellen.values() for s in v)
print("gepaarte Schluessel je Quelle:", dict(db.most_common()))

PUB = {"GILGFVFTL", "YLQPRTFLL", "TTDPSFLGRY", "NLVPMVATV", "GLCTLVAML"}
zeilen = list(csv.DictReader(open(test)))
stat = collections.defaultdict(lambda: collections.Counter())
details = []
for r in zeilen:
    ep = r["epitope_aa"].strip().upper()
    a = r["cdr3_alpha_aa"].strip().upper()
    b = r["cdr3_beta_aa"].strip().upper()
    gruppe = "public" if ep in PUB else "privat"
    q = paar_quellen.get((a, b, ep), set())
    qa = kette_quellen.get((a, "TRA", ep), set())
    qb = kette_quellen.get((b, "TRB", ep), set())
    ausser = (q | qa | qb) - {"VDJDB"}
    stat[gruppe]["n"] += 1
    if q:                     stat[gruppe]["paar_gefunden"] += 1
    if q - {"VDJDB"}:         stat[gruppe]["paar_ausserhalb_vdjdb"] += 1
    if qa or qb:              stat[gruppe]["kette_gefunden"] += 1
    if ausser:                stat[gruppe]["kette_ausserhalb_vdjdb"] += 1
    if len(paar_pmids.get((a, b, ep), set())) > 1:
        stat[gruppe]["mehrere_pmids"] += 1
    details.append((r["tcr_id"], ep, gruppe, len(q), len(ausser),
                    len(paar_pmids.get((a, b, ep), set()))))

print()
for g in ("public", "privat"):
    s = stat[g]; n = s["n"]
    print(f"--- {g}  n = {n}")
    for k in ("paar_gefunden", "paar_ausserhalb_vdjdb", "kette_gefunden",
              "kette_ausserhalb_vdjdb", "mehrere_pmids"):
        print(f"    {k:26s} {s[k]:5d}   {100*s[k]/n:5.1f} %")

with open(sys.argv[3], "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["tcr_id", "epitope", "gruppe", "n_quellen_paar",
                "n_quellen_ausser_vdjdb", "n_pmids"])
    w.writerows(details)
print(f"\nDetails -> {sys.argv[3]}")
