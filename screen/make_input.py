"""Build screen_input.csv: the four numeric columns of the authors' results file (93 rows each),
for an independent `rngdetect screen` (CPU, default index). Run from the repository root."""
import csv

rows = list(csv.DictReader(open("authors_results_file.csv", encoding="utf-8")))
with open("screen/screen_input.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["global_r2", "global_p", "global_q", "indiv_mean_r2_all"])
    for r in rows:
        w.writerow([r["global_r2"], r["global_p"], r["global_q"], r["indiv_mean_r2"]])
