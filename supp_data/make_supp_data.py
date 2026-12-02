#!/usr/bin/env python3
# ======================================================================================================
# make_supp_data.py
#
# Purpose: Build the five Data S files cited in the paper from tables written by steps 01, 03, 05 and 07.
#          Nothing is computed here: tables are copied, placed on workbook sheets, or merged by gene.
# Paper:   Data S1 to S5.
# Input:   03_promoters/data/human_weber_class_go_enrichment.tsv                           (Data S1)
#          07_wgcna/data/variance_filter_sweep.tsv, module_dmp_enrichment_length_adjusted.tsv (Data S2)
#          05_differential/data/{dmp,dmr}[_hyper|_hypo]_go_kegg_enrichment.tsv              (Data S3)
#          01_genome_toolkit/data/jaspar_ortholog_bridge.tsv, tf_dlaeve_guide.tsv, dbd_identity.tsv,
#          tf_orthology_funnel.tsv, tree_coortholog_clades.tsv; Cis-BP family thresholds  (Data S4)
#          03_promoters/data/promoter_weber_classification.tsv, promoter_methylation_per_gene.tsv,
#          promoter_meth_vs_expression.tsv                                                 (Data S5)
# Output:  supp_data/Data_S1_human_promoter_class_GO_KEGG.tsv
#          supp_data/Data_S2_WGCNA_sweep_and_length_adjusted_enrichment.xlsx
#          supp_data/Data_S3_DMP_DMR_GO_KEGG_by_direction.xlsx
#          supp_data/Data_S4_JASPAR_motif_to_Dlaeve_assignment.xlsx
#          supp_data/Data_S5_promoter_class_methylation.tsv
# Run:     python3 supp_data/make_supp_data.py      (from the repository root, after steps 01 to 08)
# Needs:   Python 3 standard library only.
# ======================================================================================================
import csv
import os
import re
import shutil
import sys
import zipfile
from xml.sax.saxutils import escape

ROOT = os.environ.get("METH_PIPE") or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "supp_data")
# Cis-BP 3.10 family thresholds: the same input file that 01_genome_toolkit.R reads.
THRESH = "/mnt/data/alfredvar/rlopezt/meth_paper/main/methylation_pipeline/01_genome_toolkit/objects/cisbp_family_thresholds.tsv"  # cluster path: edit to run elsewhere
# A promoter is called methylated above this mean beta, as in section [9] of 03_promoters.R.
METH_CUT = 0.2

csv.field_size_limit(2 ** 31 - 1)


def src(*parts):
    """Path of a pipeline table; stops with the name of the missing file if a step has not been run."""
    path = parts[0] if os.path.isabs(parts[0]) else os.path.join(ROOT, *parts)
    if not os.path.isfile(path):
        sys.exit("missing input: %s\nrun the step that writes it, then run this script again" % path)
    return path


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return [row for row in csv.reader(fh, delimiter="\t")]


# ---- minimal .xlsx writer (an .xlsx file is a zip archive of XML parts) -------------------------------
NUMBER = re.compile(r"^-?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?$")
LEADING_ZERO = re.compile(r"^-?0\d")
NOT_XML = re.compile(u"[\x00-\x08\x0b\x0c\x0e-\x1f]")
NS = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG = "http://schemas.openxmlformats.org/package/2006"
HEAD = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'


def col_letters(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def sheet_xml(rows):
    """Header row as text; below it numbers as numeric cells, NA and empty as empty cells, the rest as text."""
    out = [HEAD, '<worksheet xmlns="%s"><sheetData>' % NS]
    for r, row in enumerate(rows, 1):
        cells = []
        for c, v in enumerate(row):
            if v == "" or (r > 1 and v == "NA"):
                continue
            ref = col_letters(c) + str(r)
            if r > 1 and NUMBER.match(v) and not LEADING_ZERO.match(v):
                cells.append('<c r="%s"><v>%s</v></c>' % (ref, v))
            else:
                cells.append('<c r="%s" t="inlineStr"><is><t xml:space="preserve">%s</t></is></c>'
                             % (ref, escape(NOT_XML.sub("", v))))
        out.append('<row r="%d">%s</row>' % (r, "".join(cells)))
    out.append("</sheetData></worksheet>")
    return "".join(out)


def write_xlsx(path, sheets):
    """sheets: list of (sheet name, rows). Fixed timestamps, so the same input gives the same file."""
    n = len(sheets)
    parts = {
        "[Content_Types].xml": HEAD + '<Types xmlns="%s/content-types">' % PKG
        + '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        + '<Default Extension="xml" ContentType="application/xml"/>'
        + '<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        + '<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
        + "".join('<Override PartName="/xl/worksheets/sheet%d.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>' % i
                  for i in range(1, n + 1)) + "</Types>",
        "_rels/.rels": HEAD + '<Relationships xmlns="%s/relationships">' % PKG
        + '<Relationship Id="rId1" Type="%s/officeDocument" Target="xl/workbook.xml"/></Relationships>' % REL,
        "xl/workbook.xml": HEAD + '<workbook xmlns="%s" xmlns:r="%s"><sheets>' % (NS, REL)
        + "".join('<sheet name="%s" sheetId="%d" r:id="rId%d"/>' % (escape(name), i, i)
                  for i, (name, _) in enumerate(sheets, 1)) + "</sheets></workbook>",
        "xl/_rels/workbook.xml.rels": HEAD + '<Relationships xmlns="%s/relationships">' % PKG
        + "".join('<Relationship Id="rId%d" Type="%s/worksheet" Target="worksheets/sheet%d.xml"/>' % (i, REL, i)
                  for i in range(1, n + 1))
        + '<Relationship Id="rId%d" Type="%s/styles" Target="styles.xml"/></Relationships>' % (n + 1, REL),
        "xl/styles.xml": HEAD + '<styleSheet xmlns="%s"><fonts count="1"><font><sz val="11"/><name val="Calibri"/></font></fonts>' % NS
        + '<fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills>'
        + '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
        + '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
        + '<cellXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/></cellXfs>'
        + '<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>',
    }
    for i, (_, rows) in enumerate(sheets, 1):
        parts["xl/worksheets/sheet%d.xml" % i] = sheet_xml(rows)
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        for name in parts:
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, parts[name].encode("utf-8"))


def workbook(filename, sheet_sources):
    sheets = [(name, read_tsv(src(*parts))) for name, parts in sheet_sources]
    for name, rows in sheets:
        longest = max(len(v) for row in rows for v in row)
        if longest > 32767:
            sys.exit("%s, sheet %s: a cell has %d characters, above the 32,767 limit of Excel" % (filename, name, longest))
    write_xlsx(os.path.join(OUT, filename), sheets)
    for name, rows in sheets:
        print("  %-62s %-28s %6d rows x %2d columns" % (filename, name, len(rows) - 1, len(rows[0])))


# ---- Data S1: human promoter-class GO and KEGG enrichment (step 03), copied unchanged ------------------
name = "Data_S1_human_promoter_class_GO_KEGG.tsv"
shutil.copyfile(src("03_promoters", "data", "human_weber_class_go_enrichment.tsv"), os.path.join(OUT, name))
rows = read_tsv(os.path.join(OUT, name))
print("  %-62s %-28s %6d rows x %2d columns" % (name, "-", len(rows) - 1, len(rows[0])))

# ---- Data S2: WGCNA variance-filter sweep and length-adjusted module enrichment (step 07) --------------
workbook("Data_S2_WGCNA_sweep_and_length_adjusted_enrichment.xlsx", [
    ("variance_quantile_sweep", ("07_wgcna", "data", "variance_filter_sweep.tsv")),
    ("module_DMP_length_adjusted", ("07_wgcna", "data", "module_dmp_enrichment_length_adjusted.tsv"))])

# ---- Data S3: GO and KEGG enrichment of DMP and DMR genes, all and by direction (step 05) --------------
workbook("Data_S3_DMP_DMR_GO_KEGG_by_direction.xlsx", [
    (sheet, ("05_differential", "data", tag + "_go_kegg_enrichment.tsv"))
    for sheet, tag in [("DMP_all", "dmp"), ("DMP_hyper", "dmp_hyper"), ("DMP_hypo", "dmp_hypo"),
                       ("DMR_all", "dmr"), ("DMR_hyper", "dmr_hyper"), ("DMR_hypo", "dmr_hypo")]])

# ---- Data S4: JASPAR motif to D. laeve gene assignment (step 01) --------------------------------------
workbook("Data_S4_JASPAR_motif_to_Dlaeve_assignment.xlsx", [
    ("jaspar_ortholog_bridge", ("01_genome_toolkit", "data", "jaspar_ortholog_bridge.tsv")),
    ("tf_dlaeve_guide", ("01_genome_toolkit", "data", "tf_dlaeve_guide.tsv")),
    ("dbd_identity", ("01_genome_toolkit", "data", "dbd_identity.tsv")),
    ("orthology_funnel_gates", ("01_genome_toolkit", "data", "tf_orthology_funnel.tsv")),
    ("tree_coortholog_clades", ("01_genome_toolkit", "data", "tree_coortholog_clades.tsv")),
    ("cisbp_family_thresholds", (THRESH,))])

# ---- Data S5: promoter CpG class, pooled promoter methylation and expression per gene (step 03) --------
# One row per protein-coding promoter of promoter_weber_classification.tsv, in that order. Promoters with
# no covered CpG are "no_coverage". baseMean is the mean normalised count of section [5] of 03_promoters.R
# (column mean_expr); it is NA for promoters without coverage and for genes below the expression filter.
def table(path, key, cols):
    rows = read_tsv(path)
    idx = [rows[0].index(c) for c in [key] + cols]
    return {r[idx[0]]: [r[i] for i in idx[1:]] for r in rows[1:]}

cls = read_tsv(src("03_promoters", "data", "promoter_weber_classification.tsv"))
ci = [cls[0].index(c) for c in ("gene_id", "weber_class", "max_oe", "whole_oe")]
meth = table(src("03_promoters", "data", "promoter_methylation_per_gene.tsv"), "gene_id", ["mean_meth", "n_cpg"])
expr = table(src("03_promoters", "data", "promoter_meth_vs_expression.tsv"), "gene_id", ["mean_expr"])
name = "Data_S5_promoter_class_methylation.tsv"
n_rows = 0
with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["gene_id", "weber_class", "cpg_oe_max", "cpg_oe_whole", "n_cpg_covered", "mean_beta",
                "methylation_state", "baseMean"])
    for r in cls[1:]:
        gene, wclass, max_oe, whole_oe = [r[i] for i in ci]
        if gene in meth:
            beta = float(meth[gene][0])
            n_cpg, mean_beta = meth[gene][1], "%.4f" % beta
            state = "methylated" if beta > METH_CUT else "unmethylated"
        else:
            n_cpg, mean_beta, state = "NA", "NA", "no_coverage"
        base = expr.get(gene, ["NA"])[0]
        base = "%.2f" % float(base) if base not in ("", "NA") else "NA"
        w.writerow([gene, wclass, "%.4f" % float(max_oe), "%.4f" % float(whole_oe), n_cpg, mean_beta, state, base])
        n_rows += 1
print("  %-62s %-28s %6d rows x %2d columns" % (name, "-", n_rows, 8))
print("Data S1 to S5 written to " + OUT)
