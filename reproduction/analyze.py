"""Reanalyze the published summary statistics and build a meeting report."""
import csv
from collections import Counter
from html import escape
from math import log10

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reproduce import OUTPUT, main as export_tables

THRESHOLD = 5e-8
ANALYSES = (
    ("Unconditional, unadjusted for transfusion", "hbf_gwas_unconditional.csv", "P*", 4000, 29),
    ("Unconditional, adjusted for transfusion", "hbf_gwas_unconditional.csv", "P†", 3301, 30),
    ("Conditional on seven selected variants", "hbf_gwas_conditional.csv", "P", 4000, 59),
)


def read_rows(filename):
    with (OUTPUT / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def rank_variants(filename, column):
    ranked = []
    for row in read_rows(filename):
        try:
            p_value = float(row[column])
        except ValueError:
            continue
        if 0 < p_value <= 1:
            ranked.append((p_value, row))
    return sorted(ranked, key=lambda entry: entry[0])


def plot_associations(analyses):
    chromosomes = sorted(
        {row["Chr"] for _, ranked in analyses for _, row in ranked},
        key=lambda value: (not value.isdecimal(), int(value) if value.isdecimal() else value),
    )
    # Use equal-width chromosome slots and physical position within each slot.
    chromosome_length = 250_000_000
    offsets = {chrom: i for i, chrom in enumerate(chromosomes)}
    figure, axes = plt.subplots(len(analyses), 1, figsize=(11, 8), sharex=True)
    for axis, (title, ranked) in zip(axes, analyses):
        x = [offsets[row["Chr"]] + int(row["HG38 position"]) / chromosome_length for _, row in ranked]
        y = [-log10(p) for p, _ in ranked]
        colors = ["#275982" if offsets[row["Chr"]] % 2 == 0 else "#7299ad" for _, row in ranked]
        axis.scatter(x, y, c=colors, s=9, alpha=0.75, linewidths=0)
        axis.axhline(-log10(THRESHOLD), color="#ac3d32", linestyle="--", linewidth=1)
        axis.set_title(title, loc="left")
        axis.set_ylabel("−log₁₀(p)")
    axes[-1].set_xticks([i + 0.5 for i in range(len(chromosomes))], chromosomes)
    axes[-1].set_xlabel("Chromosome · GRCh38 position within each slot")
    figure.tight_layout()
    figure.savefig(OUTPUT / "hbf_associations.png", dpi=160)
    plt.close(figure)


def main():
    export_tables()
    summary = []
    significant = []
    analyses = []
    for title, filename, column, expected_numeric, expected_significant in ANALYSES:
        ranked = rank_variants(filename, column)
        passing = [(p, row) for p, row in ranked if p < THRESHOLD]
        if (len(ranked), len(passing)) != (expected_numeric, expected_significant):
            raise ValueError(f"Unexpected results for {title}")
        minimum = ranked[0][0]
        leaders = [row["Marker_ID"] or f'{row["Chr"]}:{row["HG38 position"]}'
                   for p, row in ranked if p == minimum]
        summary.append([title, column, len(ranked), len(passing), f"{minimum:.4g}", ", ".join(leaders)])
        significant.extend([title, row["Chr"], row["HG38 position"], row["Marker_ID"],
                            row["Nearest gene"], row[column]] for _, row in passing)
        analyses.append((title, ranked))

    variants = read_rows("candidate_pain_variants.csv")
    genes = Counter(row["Gene"] for row in variants if row["Gene"])
    variant_count = len({row["SNP"] for row in variants})
    if len(variants) != variant_count:
        raise ValueError("Duplicate IDs in the candidate list")
    fields = ["Analysis", "P-value column", "Valid p-values", "Rows passing threshold",
              "Minimum p", "Variant IDs tied for minimum"]
    with (OUTPUT / "benchmark_summary.csv").open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream).writerows([fields, *summary])
    with (OUTPUT / "significant_variants.csv").open("w", encoding="utf-8", newline="") as stream:
        csv.writer(stream).writerows([
            ["Analysis", "Chr", "GRCh38 position", "Marker_ID", "Nearest gene", "P-value"],
            *significant,
        ])
    plot_associations(analyses)

    headings = "".join(f"<th>{escape(label)}</th>" for label in fields)
    table = "".join("<tr>" + "".join(f"<td>{escape(str(value))}</td>" for value in row) + "</tr>"
                    for row in summary)
    (OUTPUT / "meeting_report.html").write_text(f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>Rampersaud et al. 2021 · Supplementary GWAS checks</title>
<style>
body {{font: 16px/1.55 system-ui,sans-serif; color:#172b3d; margin:3rem auto;
max-width:1050px; padding:0 1rem}}
table {{border-collapse:collapse; width:100%}} td,th {{padding:.6rem; text-align:left;
border-bottom:1px solid #c7d4df; vertical-align:top}} img {{max-width:100%}}
</style>
<h1>Reproducing the published HbF GWAS summary checks</h1>
<p>Rampersaud et al. (2021) · Supplemental Tables 2, 3 and 5</p>
<h2>Genome-wide significance</h2>
<p>Each GWAS workbook lists its top 4,000 variants. The cutoff is p &lt; 5 × 10<sup>−8</sup>.
Counts refer to variant rows. The adjusted column contains 699 entries without valid p-values.</p>
<table><thead><tr>{headings}</tr></thead><tbody>{table}</tbody></table>
<p>The Supplemental Table 3 worksheet heading says “unconditional.” The supplemental methods
describe conditioning on seven variants. The analysis labels follow the methods.</p>
<h2>Association plots from the supplied variants</h2>
<p>Each dot represents one reported variant with a valid p-value. The dashed line marks
the genome-wide threshold. The plots cover only variants published in the spreadsheets.</p>
<img src="hbf_associations.png" alt="Three association plots with the genome-wide threshold">
<h2>Candidate pain variants</h2>
<p>Supplemental Table 5 contains {variant_count} unique SNP IDs across {len(genes)}
distinct nonempty gene labels.</p>
<h2>Scope of reproduction</h2>
<p>Python rebuilt the supplementary tables, counted and ranked reported associations,
and plotted their reported p-values. An independent GWAS or rerun of the longitudinal pain
models requires linked participant-level genotypes, phenotypes and covariates.</p>
<p><a href="benchmark_summary.csv">Benchmark summary</a> ·
<a href="significant_variants.csv">All rows passing the cutoff</a> ·
<a href="candidate_pain_variants.csv">Candidate variants</a> · <a href="analyze.py">Python analysis</a></p>
</html>""", encoding="utf-8")
    print(f"Verified {len(significant)} threshold-passing rows across three analyses.")
    print(f"Verified {variant_count} candidate IDs across {len(genes)} gene labels.")
    print(f"Report saved to {OUTPUT / 'meeting_report.html'}")


if __name__ == "__main__":
    main()
