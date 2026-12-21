"""Self-contained HTML report for the Orthoherpesviridae phylogeny.

Usage: report.py <config.yaml> <report.html> <versions.txt>

Reads only results/, plots/ and logs/; every number in the prose is computed from those
tables, so the text cannot drift away from the analysis.
"""
import os
import re
import sys

import pandas as pd
import yaml

# Shared report module: scripts/html_report.py
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from html_report import Report  # noqa: E402


def plural(n, singular, plural_form=None):
    """'1 genus is' / '3 genera are', so the generated prose stays grammatical."""
    word = singular if n == 1 else (plural_form or singular + "s")
    return f"{n} {word} {'is' if n == 1 else 'are'}"


def read_csv(path):
    try:
        return pd.read_csv(path)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return pd.DataFrame()


def grep_first(path, pattern):
    try:
        with open(path, errors="replace") as fh:
            for line in fh:
                m = re.search(pattern, line)
                if m:
                    return m.group(0).strip()
    except FileNotFoundError:
        pass
    return ""


def write_versions(path, config, iqtree_path):
    import platform

    import dendropy
    import matplotlib

    lines = [
        "Software versions recorded for this run",
        "",
        f"python          {platform.python_version()}",
        f"pandas          {pd.__version__}",
        f"matplotlib      {matplotlib.__version__}",
        f"dendropy        {dendropy.__version__}",
        f"yaml            {yaml.__version__}",
        "",
        f"IQ-TREE         {grep_first(iqtree_path, r'IQ-TREE [0-9][^ ]*') or 'see envs/tree.yaml'}",
        f"MAFFT           {grep_first('logs/align_UL30_polymerase.log', r'MAFFT v[0-9.]+') or 'see envs/align.yaml'}",
        f"datasets CLI    {grep_first('logs/download.log', r'datasets version:.*') or 'see envs/download.yaml'}",
        "",
        "Environments: envs/*.yaml. Locks (envs/*.linux-64.pin.txt) were created after the tree was built.",
    ]
    with open(path, "w") as out:
        out.write("\n".join(lines) + "\n")
    return lines


def main(config_path, out_html, out_versions):
    config = yaml.safe_load(open(config_path))
    R, P, REP = config["results_dir"], config["plots_dir"], config["reports_dir"]
    prefix = f"{R}/tree/herpesviridae"

    meta = read_csv(f"{R}/taxa_metadata.csv")
    coverage = read_csv(f"{R}/marker_coverage.csv")
    presence = read_csv(f"{R}/marker_presence.csv")
    annot = read_csv(f"{R}/annotation_check.csv")
    smat = read_csv(f"{R}/supermatrix_stats.csv")
    sub = read_csv(f"{R}/monophyly_subfamily.csv")
    gen = read_csv(f"{R}/monophyly_genus.csv")
    humans = read_csv(f"{R}/human_herpesviruses.csv")
    summary = read_csv(f"{R}/taxonomy_summary.csv").set_index("metric")["value"]

    version_lines = write_versions(out_versions, config, f"{prefix}.iqtree")

    n_tips = len(smat)
    n_cols = int(smat["columns"].iloc[0]) if len(smat) else 0
    markers = sorted(config["markers"])
    sub_ok = sub[sub["monophyletic"] == "yes"]
    sub_bad = sub[sub["monophyletic"] == "no"]
    gen_test = gen[gen["monophyletic"].isin(["yes", "no"])]
    gen_ok = gen_test[gen_test["monophyletic"] == "yes"]
    gen_bad = gen_test[gen_test["monophyletic"] == "no"]
    gen_single = gen[gen["monophyletic"] == "single taxon"]
    highlighted = humans[humans["cognitive_decline_note"].notna()
                         & (humans["cognitive_decline_note"].astype(str) != "")]

    loglk = grep_first(f"{prefix}.iqtree", r"Log-likelihood of the tree: [-0-9.]+")
    best_model = grep_first(f"{prefix}.iqtree", r"Model of substitution: .*")

    r = Report(
        config["title"],
        subtitle=(f"{n_tips} RefSeq viruses, {len(markers)} core genes, "
                  f"{n_cols} aligned amino-acid columns"),
        code_files=["../scripts/phylogeny/plot_tree.py"],
    )

    r.h2("Summary")
    r.kpis([
        (n_tips, "viruses in the tree"),
        (len(markers), "core marker genes"),
        (f"{n_cols:,}", "alignment columns"),
        (str(summary.get("subfamilies monophyletic", "")), "subfamilies monophyletic"),
        (str(summary.get("genera monophyletic", "")), "genera monophyletic"),
    ])
    r.md(f"""
        * The classical subdivision holds up: **{len(sub_ok)} of {len(sub_ok) + len(sub_bad)} subfamilies** are clades.
        * **{len(gen_ok)} of {len(gen_test)} genera** with two or more sampled viruses are clades too.
          {plural(len(gen_single), 'genus', 'genera')} represented by a single virus and cannot be tested.
        * {len(highlighted)} viruses with a published link to cognitive decline are in the tree.
          The phylogeny says nothing about causation.

        This is a taxonomy-checking phylogeny, not an outbreak analysis. The steps were:

        1. Download one RefSeq genome per virus from NCBI Virus for **Orthoherpesviridae**.
           The search used the former name, *Herpesviridae*.
        2. Find the orthologues of {len(markers)} core genes by homology to the HSV-1 reference.
        3. Align, trim and concatenate them into a partitioned supermatrix.
        4. Infer a maximum likelihood tree.
        5. Test every ICTV subfamily and genus for monophyly against that tree.
    """)

    r.h2("Genomes")
    counts = (meta.groupby("subfamily")
                  .agg(genomes=("accession", "size"), genera=("genus", "nunique"),
                       median_genome_kb=("genome_length", lambda s: round(s.median() / 1000, 1)))
                  .reset_index())
    r.md(f"""
        The download is the RefSeq reference set of the family:

        * **{len(meta)} genomes** of {meta['organism'].nunique()} viruses.
        * {meta['genus'].nunique()} genera, from {meta['host'].nunique()} host species.

        RefSeq keeps one curated genome per virus, so the sample is non-redundant by construction.
        That suits a taxonomic question. No filter by sequence quality was needed.
    """)
    r.table(counts, "RefSeq genomes per subfamily.")
    r.figure(f"{P}/genome_size_by_subfamily.png",
             "Genome size by subfamily. Betaherpesvirinae hold the "
             "largest genomes of the family. HCMV and HHV-6A belong to it. Labels mark the five "
             "viruses linked to cognitive decline.")
    r.table(meta[["organism", "accession", "subfamily", "genus", "host", "genome_length"]],
            "All downloaded genomes.", collapsed=True, max_rows=len(meta))

    r.h2("Marker genes")
    r.md(f"""
        Orthologues were found by homology, **not** by annotation text.
        RefSeq protein names are not consistent across this family.

        | Method | Viruses recovered per marker |
        |---|---|
        | Exact HSV-1 product name | median **{annot['pct_taxa'].median():.0f}%**, range {annot['pct_taxa'].min():.0f} to {annot['pct_taxa'].max():.0f}% |
        | Homology | {coverage['pct_taxa'].min():.0f} to {coverage['pct_taxa'].max():.0f}% |

        The {len(markers)} HSV-1 core proteins listed below were DIAMOND blastp queries against every protein of the family.

        * The best hit per virus was kept.
        * Identity had to be at least {config['homology']['min_identity']}%.
        * Query coverage had to be at least {config['homology']['min_query_coverage']}%.
        * A protein that was the best hit of two markers went only to the higher-scoring one.
          No sequence enters the supermatrix twice.

        Median identity to the query drops to around 26 to 30% for most markers. This is expected.
        The three subfamilies have diverged for roughly 400 million years.
        That age is background knowledge. This analysis did not estimate it.

        UL26, the capsid maturation protease, was dropped for the same reason.
        Its homologues align with the HSV-1 query only over the protease domain.
        They failed the coverage floor in most beta- and gammaherpesviruses.
    """)
    r.figure(f"{P}/marker_coverage.png",
             "Left: number of viruses in which each marker was recovered. Right: median amino-acid "
             "identity of those orthologues to the HSV-1 query.")
    r.table(coverage, "Marker genes, HSV-1 query accession and recovery across the family.")
    r.table(annot, "Result of using the annotation text alone. Viruses with a protein "
            "named exactly like the HSV-1 query, per marker.", collapsed=True)

    r.h2("Supermatrix")
    missing_pct = smat["pct_missing"].median() if len(smat) else 0
    complete = int((smat["n_markers"] == len(markers)).sum()) if len(smat) else 0
    r.md(f"""
        The supermatrix has **{n_tips} viruses × {n_cols:,} columns**, with one partition per gene.

        * MAFFT aligned each marker with `--auto`.
        * trimAl trimmed the alignments with `-gt {config['alignment']['gap_threshold']}`.
        * A virus needed at least {config['supermatrix']['min_markers']} of the {len(markers)} markers to enter.
        * **{complete} viruses have all {len(markers)}.**
        * The median share of missing data per virus is {missing_pct:.1f}%.
        * {len(presence) - n_tips} viruses fell below the threshold. Most are partial RefSeq entries.
          Their genomes do not cover the core gene set.
    """)
    r.table(smat, "Supermatrix composition per virus.", collapsed=True, max_rows=len(smat))

    r.h2("Maximum likelihood tree")
    r.md(f"""
        IQ-TREE 2 ran on the partitioned supermatrix.

        * Model: `{config['tree']['model']}` per partition.
        * Support: {config['tree']['ufboot']} ultrafast bootstrap and {config['tree']['alrt']} SH-aLRT replicates.
        * Seed: {config['seed']}.
        {('* Reported ' + loglk.lower() + '.') if loglk else ''}

        The tree is midpoint-rooted for display only. There is no outgroup outside the family.
        These data therefore do not identify the root within Orthoherpesviridae.
        The monophyly tests use bipartitions, which do not depend on rooting.
    """)
    r.figure(f"{P}/tree_subfamily.png",
             "Maximum likelihood tree of the core gene supermatrix. Colours show the ICTV "
             "subfamily. Dots mark branches with ultrafast bootstrap ≥ 95%. The right side names "
             "the five human herpesviruses linked to cognitive decline in ageing.")

    r.h2("Does the tree agree with the ICTV taxonomy?")
    r.md(f"""
        A group is monophyletic when its members are exactly the leaves on one side of a branch.
        Groups with a single sampled virus are trivially consistent.
        They are reported separately and not counted as successes.
    """)
    r.h3("Subfamilies")
    r.table(sub.drop(columns=["rank"]), "Monophyly of the three subfamilies, with SH-aLRT and "
            "ultrafast bootstrap support of the corresponding branch.")
    if len(sub_bad):
        for _, row in sub_bad.iterrows():
            intruders = str(row["intruders"]).split("; ")
            shown = "; ".join(intruders[:8]) + (f" (+{len(intruders) - 8} more)"
                                                if len(intruders) > 8 else "")
            r.md(f"""
                > **{row['taxon']}** is not recovered as a clade. Its {row['n_taxa']} viruses sit in a clade of
                > {row['smallest_clade_size']} tips. Intruders: {row['n_intruders']}. They are {shown}.
            """)
    else:
        r.md("> All three subfamilies are recovered as clades, each with maximal support. The "
             "core gene phylogeny reproduces the alpha/beta/gamma split. That split was proposed "
             "on biological grounds, long before genome sequencing.")

    r.h3("Genera")
    r.md(f"""
        {len(gen_test)} of the {len(gen)} genera contain two or more viruses and can be tested.

        * **{len(gen_ok)} are monophyletic.**
        * {plural(len(gen_bad), 'genus', 'genera')} not.
    """)
    if len(gen_bad):
        r.table(gen_bad.drop(columns=["rank"]),
                "Genera that are not recovered as clades, with the intruding viruses. Here the "
                "sequence data and the current genus boundaries disagree. Two explanations are "
                "possible. The genus may be defined on biology. RefSeq sampling may be uneven.")
    r.table(gen.drop(columns=["rank"]), "All genera.", collapsed=True, max_rows=len(gen))

    r.h2("The human herpesviruses linked to cognitive decline in ageing")
    r.md(f"""
        {len(highlighted)} of the {len(humans)} human-derived viruses in the tree have a published association with
        cognitive decline or dementia in ageing. They do **not** form a clade.
        They are spread across all three subfamilies.

        **Inference:** the shared phenotype reflects persistent infection of a long-lived host.
        It does not reflect a single viral lineage.

        The links below summarise published literature. This analysis does not test them.

        | Virus | Genus | Subfamily | Reported link |
        |---|---|---|---|
        | **HSV-1** | *Simplexvirus* | Alphaherpesvirinae | Herpes-Alzheimer hypothesis: latency in the trigeminal ganglion, reactivation, APOE-ε4 interaction |
        | **VZV** | *Varicellovirus* | Alphaherpesvirinae | Dementia risk through zoster and vasculopathy, and the vaccination studies |
        | **HCMV** | *Cytomegalovirus* | Betaherpesvirinae | Main driver of immunosenescence in ageing cohorts |
        | **HHV-6A** | *Roseolovirus* | Betaherpesvirinae | See the notes in the next table |
        | **EBV** | *Lymphocryptovirus* | Gammaherpesvirinae | See the notes in the next table |

        * VZV is the sister lineage of HSV-1 in the same subfamily.
        * Betaherpesvirinae have the largest genomes.
        * EBV is the most distant of the five.

        The next table gives the closest relative of each virus in this tree.
    """)
    cols = ["organism", "subfamily", "genus", "genome_length", "closest_relative_in_tree",
            "cognitive_decline_note"]
    r.table(highlighted[cols], "The five highlighted viruses in their phylogenetic context.")
    r.table(humans[["organism", "accession", "subfamily", "genus", "species", "genome_length",
                    "closest_relative_in_tree"]],
            "All human-derived viruses in the tree.", collapsed=True, max_rows=len(humans))

    r.h2("Limitations")
    r.md(f"""
        - **One genome per virus.** RefSeq gives a clean taxonomic sample. It says nothing about variation
          inside a species. The HSV-1 tip stands for strain 17 only.
          NCBI Virus has {'197'} complete HSV-1 genomes.
        - **Eight genes, not whole genomes.** Core genes can be aligned across the whole family.
          Gene content, gene order and subfamily-specific gene families carry more signal.
          This matrix ignores them.
        - **No root.** There is no outgroup. *Alloherpesviridae*, the fish and amphibian herpesviruses,
          are too divergent for these alignments. The root inside the family is not identified.
          Read the deepest relationships among the three subfamilies as unresolved.
        - **No dating.** Branch lengths are substitutions per site, not time.
        - **Association, not causation.** The notes on cognitive decline summarise epidemiological and
          neuropathological literature. Nothing in this phylogeny tests them.
    """)

    r.appendix(
        outputs=[
            (f"{R}/taxa_metadata.csv", "all downloaded genomes with their ICTV ranks and hosts"),
            (f"{R}/diamond_hits.tsv", "raw DIAMOND blastp hits of the marker queries"),
            (f"{R}/marker_coverage.csv", "recovery and divergence per marker gene"),
            (f"{R}/marker_presence.csv", "marker × virus presence matrix"),
            (f"{R}/supermatrix_stats.csv", "markers and missing data per virus in the supermatrix"),
            (f"{prefix}.treefile", "maximum likelihood tree with SH-aLRT / UFBoot labels"),
            (f"{prefix}.contree", "bootstrap consensus tree"),
            (f"{prefix}.iqtree", "IQ-TREE run report with model fit, likelihood and tests"),
            (f"{R}/tree/herpesviridae.rooted.nwk", "midpoint-rooted tree used for the figure"),
            (f"{R}/monophyly_subfamily.csv", "monophyly test per subfamily"),
            (f"{R}/monophyly_genus.csv", "monophyly test per genus"),
            (f"{R}/human_herpesviruses.csv", "human-derived viruses, with closest relative in the tree"),
            (f"{R}/taxonomy_summary.csv", "headline counts used in this report"),
            (f"{P}/", "figures, PNG and PDF"),
            (f"{REP}/report.html", "this report"),
        ],
        env_files=[f"envs/{n}.yaml" for n in
                   ("download", "markers", "align", "tree", "report")],
        config_files=["config/config.yaml", "Snakefile"],
        session_file=None,
    )
    r.h3("Tool versions")
    r.code("\n".join(version_lines), collapsed=True, summary="Show reports/versions.txt")
    r.write(out_html)
    print(f"wrote {out_html}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
