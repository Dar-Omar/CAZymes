# add_taxonomy.awk
#
# Add MMseqs2 taxonomy (LCA) to the CAZyme table, matched by the first column (Gene ID).
#
#   awk -f scripts/add_taxonomy.awk tax_prot_lca.tsv <table.tsv> > <table_taxonomy.tsv>
#
# File 1: MMseqs2 easy-taxonomy result_lca.tsv, run with --tax-lineage 1
#         (id, taxid, rank, name, ..., lineage as the last column)
# File 2: the CAZyme table (header line; Gene ID in column 1)
#
# Adds two columns:
#   taxonomy       full lineage; "root" if the hits span several domains;
#                  "unclassified" if there was no usable hit or no result
#   taxonomy_rank  rank of the classification (superkingdom reported as domain)
# Quotes are removed from the header line (DuckDB writes "EC#" and "#ofTools").
# The number of CAZymes without any taxonomy result is printed to stderr.

BEGIN { FS = OFS = "\t" }

# 1st file: MMseqs2 result_lca.tsv
NR == FNR {
    if ($2 == "0") {                          # no usable hit
        lin = "unclassified"; rk = "unclassified"
    } else if ($3 == "no rank") {             # hits span domains -> only the root is shared
        lin = "root"; rk = "root"
    } else {
        lin = (NF >= 5 && $NF != "") ? $NF : $4   # lineage is the last column
        rk  = ($3 == "superkingdom") ? "domain" : $3
    }
    tax[$1] = lin; rank[$1] = rk
    next
}

# 2nd file: the CAZyme table
FNR == 1 { gsub(/"/, ""); print $0, "taxonomy", "taxonomy_rank"; next }
{
    if ($1 in tax) print $0, tax[$1], rank[$1]
    else         { print $0, "unclassified", "unclassified"; missing++ }
}

END { printf "CAZymes without a taxonomy result: %d\n", missing + 0 > "/dev/stderr" }
