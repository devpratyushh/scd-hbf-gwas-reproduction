"""Explore the published HbF GWAS and candidate pain-variant tables."""
from pathlib import Path

import altair as alt
import numpy as np
import pandas as pd
import streamlit as st

DATA = Path(__file__).resolve().parent
CUTOFF = 5e-8
ANALYSES = {
    "Unconditional · unadjusted for transfusion": ("hbf_gwas_unconditional.csv", "P*"),
    "Unconditional · adjusted for transfusion": ("hbf_gwas_unconditional.csv", "P†"),
    "Conditional · seven selected variants": ("hbf_gwas_conditional.csv", "P"),
}
CHROMOSOMES = [str(n) for n in range(1, 23)] + ["X", "Y"]
CHROMOSOME_INDEX = {chromosome: index for index, chromosome in enumerate(CHROMOSOMES)}

st.set_page_config(page_title="Sickle cell research | HbF GWAS", layout="wide")


@st.cache_data
def load_csv(filename):
    return pd.read_csv(DATA / filename)


def search_rows(frame, columns, query):
    if not query.strip():
        return frame
    matches = pd.Series(False, index=frame.index)
    for column in columns:
        matches |= frame[column].astype("string").str.contains(
            query.strip(), case=False, regex=False, na=False
        )
    return frame[matches]


def download(label, frame, filename):
    st.download_button(label, frame.to_csv(index=False), filename, "text/csv")


def association_chart(frame, chromosomes):
    dots = alt.Chart(frame).mark_circle(size=36, opacity=0.72).encode(
        x=alt.X("Plot position:Q", title="Chromosome · GRCh38",
                scale=alt.Scale(nice=False, zero=False, domain=[
                    CHROMOSOME_INDEX[chromosomes[0]], CHROMOSOME_INDEX[chromosomes[-1]] + 1
                ]),
                axis=alt.Axis(values=[CHROMOSOME_INDEX[c] + 0.5 for c in chromosomes],
                              labelExpr=f"{CHROMOSOMES!r}[floor(datum.value)]")),
        y=alt.Y("−log₁₀(p):Q", title="−log₁₀(p)"),
        color=alt.Color("Passes cutoff:N", scale=alt.Scale(
            domain=[False, True], range=["#739baa", "#116659"]), legend=None),
        tooltip=[
            alt.Tooltip("Marker_ID:N", title="Variant"),
            alt.Tooltip("Nearest gene:N"),
            alt.Tooltip("Chr:N", title="Chromosome"),
            alt.Tooltip("HG38 position:Q", format=",d"),
            alt.Tooltip("p-value:Q", format=".3e"),
        ],
    )
    threshold = alt.Chart(pd.DataFrame({"Threshold": [-np.log10(CUTOFF)]})).mark_rule(
        color="#a64d38", strokeDash=[6, 4]
    ).encode(y="Threshold:Q")
    return (dots + threshold).properties(height=340)


st.caption("RAMPERSAUD ET AL. · BLOOD ADVANCES · 2021")
st.title("Fetal hemoglobin GWAS")
st.markdown("Reproduce and inspect the published summary-table results for fetal hemoglobin and pain-related variants.")

st.subheader("Quick-start guide")
steps = st.columns(3)
steps[0].markdown("**1. Check the benchmarks**  \nStart in **Reproduction summary** to see the counts, leading variants, and three plots.")
steps[1].markdown("**2. Inspect a variant**  \nOpen **GWAS explorer**, choose an analysis, and search for a SNP or gene. Turn on the significance filter to see passing rows.")
steps[2].markdown("**3. Look up a pain candidate**  \nOpen **Candidate pain variants** and search for a SNP or gene. Download the matching records for review.")

with st.expander("User manual · reading the results and reproducing the checks"):
    st.markdown(
        "- **Inputs.** Supplemental Tables 2 and 3 supply published HbF GWAS results. "
        "Supplemental Table 5 supplies 122 candidate pain SNPs and their references.\n"
        "- **Expected counts.** The three analyses have 29, 30, and 59 passing variant rows "
        "at p < 5 × 10⁻⁸. The adjusted column has 3,301 valid p-values.\n"
        "- **Read the plot.** Each point is a variant. Chromosome and position are horizontal, "
        "smaller p-values appear higher, and the dashed line marks the cutoff. "
        "The plots show the variants supplied in the workbooks.\n"
        "- **Rerun locally.** Run the commands below from the reproduction directory. "
        "Keep the original Excel files one directory above it.\n"
        "- **Data needed for a full rerun.** Refitting the GWAS requires participant genotypes, "
        "baseline HbF and covariates. Refitting the pain models also requires linked yearly "
        "pain and treatment records."
    )
    st.code(
        "python -m pip install -r requirements.txt\n"
        "python analyze.py\n"
        "python -m streamlit run dashboard.py",
        language="bash",
    )
summary_tab, gwas_tab, candidate_tab = st.tabs(["Reproduction summary", "GWAS explorer", "Candidate pain variants"])

with summary_tab:
    summary = load_csv("benchmark_summary.csv")
    metrics = st.columns(3)
    for metric, label, count in zip(
        metrics,
        ("Unconditional", "Transfusion-adjusted", "Conditional"),
        summary["Rows passing threshold"],
    ):
        metric.metric(label, f"{count:,}", help="Variant rows passing p < 5 × 10⁻⁸")
    st.caption("Genome-wide cutoff p < 5 × 10⁻⁸. Counts refer to variant rows.")
    st.dataframe(summary, hide_index=True, width="stretch", column_config={
        "Minimum p": st.column_config.NumberColumn(format="scientific"),
    })
    st.image(str(DATA / "hbf_associations.png"), caption="Association plots from the published variant rows")
    left, right = st.columns(2)
    with left:
        download("Download benchmarks", summary, "benchmark_summary.csv")
    with right:
        download("Download all significant rows", load_csv("significant_variants.csv"), "significant_variants.csv")

with gwas_tab:
    analysis = st.selectbox("Analysis", list(ANALYSES))
    filename, p_column = ANALYSES[analysis]
    source = load_csv(filename)
    p_values = pd.to_numeric(source[p_column], errors="coerce")
    valid = p_values.gt(0) & p_values.le(1)
    results = source.loc[valid].assign(**{"p-value": p_values.loc[valid]})
    results["Chr"] = results["Chr"].astype(str)
    results["Passes cutoff"] = results["p-value"] < CUTOFF
    results["−log₁₀(p)"] = -np.log10(results["p-value"])
    results["Plot position"] = results["Chr"].map(CHROMOSOME_INDEX) + results["HG38 position"] / 250_000_000
    available = [chromosome for chromosome in CHROMOSOMES if chromosome in set(results["Chr"])]
    left, right = st.columns(2)
    chromosomes = left.multiselect("Chromosomes", available, placeholder="All chromosomes")
    query = right.text_input("Search by variant ID or nearest gene", key="gwas_query")
    significant_only = st.checkbox("Show only rows passing the genome-wide cutoff")
    filtered = results[results["Chr"].isin(chromosomes or available)]
    filtered = search_rows(filtered, ["Marker_ID", "Nearest gene"], query)
    if significant_only:
        filtered = filtered[filtered["Passes cutoff"]]
    filtered = filtered.sort_values("p-value", kind="stable")
    st.caption(f"{len(filtered):,} matching rows · {valid.sum():,} valid p-values of {len(source):,} supplied rows · column {p_column}")
    if filtered.empty:
        st.info("No variants match these filters.")
    else:
        shown_chromosomes = [chromosome for chromosome in available if chromosome in set(filtered["Chr"])]
        st.altair_chart(association_chart(filtered, shown_chromosomes), use_container_width=True)
        table = filtered.drop(columns="Plot position")
        st.dataframe(table, hide_index=True, width="stretch", column_config={
            "p-value": st.column_config.NumberColumn(format="scientific"),
        })
        download("Download filtered GWAS rows", table, "filtered_gwas.csv")

with candidate_tab:
    candidates = load_csv("candidate_pain_variants.csv")
    st.metric("Unique candidate SNPs", candidates["SNP"].nunique())
    query = st.text_input("Search by candidate SNP or gene", key="candidate_query")
    filtered = search_rows(candidates, ["SNP", "Gene"], query)
    st.caption(f"{len(filtered):,} matching rows")
    if filtered.empty:
        st.info("No candidate variants match this search.")
    else:
        st.dataframe(filtered, hide_index=True, width="stretch")
        download("Download matching candidates", filtered, "filtered_candidates.csv")

with st.expander("Sources and reproduction scope"):
    st.markdown(
        "The dashboard uses Supplemental Tables 2, 3 and 5. The methods describe "
        "Supplemental Table 3 as conditional on seven variants, although the worksheet "
        "heading says unconditional. The tables provide published summary statistics. "
        "Refitting the original GWAS or longitudinal pain models requires linked "
        "participant-level genotypes and clinical data."
    )
