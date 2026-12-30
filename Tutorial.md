# CAZymes Tutorial

## Requirements

- [dbCAN3](https://dbcan.readthedocs.io/en/latest/installation.html)
- [HMMER](http://hmmer.org/) 3.4 (`hmmsearch`)
- [Pfam-A.hmm 38.1](https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam38.1/)
- [SeqKit](https://bioinf.shenwei.me/seqkit/)
- [DuckDB](https://duckdb.org) 1.5.5
- [`mgy_proteins_pfam.parquet`](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/)
- [pandas](https://pandas.pydata.org/pandas-docs/version/3.0/) 3.0.6
- [matplotlib](https://matplotlib.org/stable/index.html) 3.11.2
- [`mgy_biomes.parquet`](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/)
- [`mgy_assemblies.tsv.gz`](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/)
- [MMseqs2](https://github.com/soedinglab/MMseqs2) 20.ae60e
- [GTDB](https://gtdb.ecogenomic.org/) Release 232
- [DIAMOND](https://github.com/bbuchfink/diamond) 2.2.8
- [metadata-rc2.parquet](https://dl.fbaipublicfiles.com/esmatlas/v2023_02/metadata-rc2.parquet)
- [Biohub API key](https://biohub.ai/api-access/api-keys), set as `BIOHUB_API_KEY` or saved in `~/.biohub_api_key`
- [aria2](https://aria2.github.io/) (`aria2c`)
- [EnzymeSifter](https://github.com/Bashton-Lab/EnzymeSifter)

## Preparation

The analysis started by obtaining the reference sequences from dbCAN3 and extracting them in FASTA format using DIAMOND:

```bash
diamond getseq --db ~/dbcan_db/CAZy.dmnd --out CAZyDB.fa
```

This produces `CAZyDB.fa`, a FASTA file containing all CAZy reference sequences from the dbCAN3 database. This fasta file contains 4,098,879 that are not all unique sequences. To obtain the non-redundant set the [`make_nr.py`](scripts/make_nr.py) script is used:

```bash
python3 scripts/make_nr.py
```

These non-redundant sequences were searched against [Pfam-A.hmm 38.1](https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam38.1/) using `hmmsearch` from [HMMER v3.4](http://hmmer.org/) using the shell script [`cazy_pfam.sh`](scripts/cazy_pfam.sh). 

```bash
sbatch scripts/cazy_pfam.sh
```

You can then count the number of non-redundant sequences with at least one hit:
```bash
awk '!/^#/ && !seen[$1]++' pfam.domtbl | wc -l
```
Expect 2,393,276

### Select CAZyme-associated Pfam families

Count how many non-redundant CAZy sequences contain each Pfam family, then keep families found in at least 100 sequences.

```bash
grep -v '^#' pfam.domtbl \
  | awk -v OFS='\t' '{split($5,a,"."); print a[1], $4, $1}' \
  | sort -u \
  | cut -f1,2 | sort | uniq -c | sort -rn \
  | awk -v OFS='\t' '{print $2, $3, $1}' > cazyme_pfam_counts.tsv
  
awk -F'\t' '$3 >= 100 {print $1}' cazyme_pfam_counts.tsv > cazyme_pfam_min100.txt
```

 This filtered to the 1,071 pfam families, all of which were represented by at least one MGnify protein.

### Retrieve candidate protein IDs from MGnify

Find MGnify proteins with at least hit for the selected Pfam families, using MGnify's precomputed Pfam annotations.

`mgy_proteins_pfam.parquet` from [MGnify Proteins 2026_07](https://ftp.ebi.ac.uk/pub/databases/metagenomics/peptide_database/2026_07/), should be placed in the working directory.

```bash
srun --partition=cpu --cpus-per-task=16 --mem=100G --time=00:10:00 \
    python3 scripts/make_hits_and_ids.py
```

Outputs:
- `cazy1071_ids.npy`: sorted, unique MGnify protein IDs as a NumPy int64 array. 668,145,215 protein identifier the input for sequence extraction.
- `cache/hits_cazy<hash>_n1071.parquet`: protein–family pairs, all 1,071 families have hits.

Users are advised to adjust the `srun` options to their clusters.

### Extract full-length candidate sequences

[`extract_shards_gz.sh`](scripts/extract_shards_gz.sh) downloads the 48 MGnify Proteins FASTA shards (~14 GB each) one at a time and keeps full-length sequences (`FL=1`) whose IDs are in `cazy1071_ids.npy`. [`prefetch_shards.sh`](scripts/prefetch_shards.sh) downloads next shards in parallel so the extractor. Each shard is deleted after extracting to save disk space.

Run each in its own screen session:

```bash
scripts/extract_shards_gz.sh        # session 1
scripts/prefetch_shards.sh          # session 2
```

Outputs:
- `cazy1071_fl.faa.gz`: full-length candidate sequences
- `cazy1071_fl.faa.gz.done` and `.counts`: finished shards and sequences kept per shard

Both scripts are resumable: rerun the same command after an interruption. The run is complete when the extractor exits with status 0 and `.done` lists all 48 shards. To check use the following two commands which shall return 48:

```bash
grep -c . cazy1071_fl.faa.gz.done

cut -f1 cazy1071_fl.faa.gz.counts | sort -u | wc -l
```

149,792,781 sequences to be retained after this step .


### Annotate candidates with dbCAN

Split the full-length candidates into chunks of 500,000 sequences and annotate each chunk with run_dbcan as a SLURM job array.

```bash
seqkit split2 -s 500000 -O chunks_1071 cazy1071_fl.faa.gz
mkdir -p logs
sbatch scripts/dbcan_1071.sh
```

The array size in the script must equal the number of chunks (`ls chunks_1071/*.faa.gz | wc -l`), or override it with `sbatch --array=1-<n_chunks>%20 scripts/dbcan_1071.sh`. The dbCAN database directory defaults to `$HOME/dbcan_db` (users can change it to what suits their systems). Resubmitting reruns only unfinished chunks.

Merge the per-chunk results with:

```bash
awk 'FNR == 1 && NR != 1 {next} 1' dbcan_1071/chunk_*/overview.tsv > dbcan_1071/overview.tsv.tmp \
  && mv dbcan_1071/overview.tsv.tmp dbcan_1071/overview.tsv
```
Then keep proteins supported by at least two of dbCAN's three methods:

```bash
awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) if ($i == "#ofTools") c=i; print; next} $c >= 2' overview.tsv > overview_2.tsv
```
Keep CAZymes with predicted substrates:

```bash
awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) if ($i == "Substrate") c=i; print; next} $c ~ /[^-;|, ]/' \
    overview_2.tsv > overview_2_substrates.tsv
```

- `overview.tsv`: proteins annotated by at least one method (expected 30,757,223)
- `overview_2.tsv`: CAZymes supported by at least two methods (expected 24,848,976)
- `overview_2_substrates.tsv`: CAZymes with known predicted substrates (expected 9,762,736)

```bash
awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) if ($i == "Substrate") c=i; next}
            {n = split($c, s, ";"); for (j=1; j<=n; j++) {gsub(/^ +| +$/, "", s[j]); if (s[j] != "" && s[j] != "-") u[s[j]]}}
            END {print length(u)}' overview_2_substrates.tsv
```
The previous command counts unique substrates (expected 46)

### Count CAZymes per substrate and group

Count, for each predicted substrate, the CAZymes whose `Substrate` field lists it, and add group the substrates. A CAZyme with several substrates (separated by ;) counts once under each.

```bash
scripts/substrate_counts.sh
```

- Output: `dbcan_1071/substrates.tsv` with columns `Count`, `Substrate`, `Group`, sorted by count

The substrate-to-group mapping (46 substrates, 16 groups plus `Other`) is defined in the script, you can edit it there to change the grouping. Substrates missing from the mapping are labelled `UNMAPPED` and reported. 

Expected: 46 substrates, no `UNMAPPED` rows.



```bash
awk -F'\t' -v OFS='\t' '
    NR == FNR { if (FNR > 1) grp[$2] = $3; next }
    FNR == 1  { for (i = 1; i <= NF; i++) if ($i == "Substrate") c = i
                print $0, "Substrate_group"; next }
    { delete seen; out = ""
      n = split($c, s, ";")
      for (j = 1; j <= n; j++) {
          gsub(/^ +| +$/, "", s[j])
          if (s[j] == "" || s[j] == "-") continue
          g = (s[j] in grp) ? grp[s[j]] : "UNMAPPED"
          if (g == "UNMAPPED") miss++
          if (!(g in seen)) { seen[g]; out = (out == "" ? g : out ";" g) }
      }
      print $0, (out == "" ? "-" : out) }
    END { if (miss) print "WARNING: " miss " substrate(s) without a group" > "/dev/stderr" }
' dbcan_1071/substrates.tsv dbcan_1071/overview_2_substrates.tsv > dbcan_1071/overview_2_substrates_group.tsv.tmp \
  && mv dbcan_1071/overview_2_substrates_group.tsv.tmp dbcan_1071/overview_2_substrates_group.tsv
```
The previous command is used to add the grouping column to dbCAN3 output

You can generate a bar plot to see the count of each group since `substrates.tsv` shows the count for individual substrates:

```bash
python3 scripts/plots/plot_groups_total.py
```

### Add MGnify biomes

Add a `Biomes` column listing every MGnify biome each CAZyme was observed in, with the number of observations, most frequent first, e.g.
`root:Host-associated:Human:Digestive system (12); root:Environmental:Aquatic:Marine (3)`.

```bash
python3 scripts/add_biomes.py
```

- Output: `dbcan_1071/overview_2_substrates_group_biomes.tsv`

A warning is printed if any CAZyme has no biome (`-`), no warnings expected.

Count CAZymes per MGnify biome and assign the biomes to one of 16 habitat categories (plus `Excluded` in this analysis). The biomes to categories mapping can be done using the script:

```bash
scripts/biome_categories.sh
```
- Output: `dbcan_1071/unique_biomes_aggregated.tsv` with columns:
  - `CAZymes`: CAZymes observed in that biome
  - `Biome`: the biome
  - `Category`: its assigned category
  - `Category_CAZymes`: distinct CAZymes in the category (a CAZyme seen in several biomes of the same category counts once)

Then add the category (or categories) of each CAZyme to the table, using the biomes to categories assignments from the output above with:

```bash
awk -F'\t' -v OFS='\t' '
    NR == FNR { if (FNR > 1) cat[$2] = $3; next }
    FNR == 1  { for (i = 1; i <= NF; i++) if ($i == "Biomes") b = i
                if (!b) { print "no Biomes column" > "/dev/stderr"; exit 1 }
                print $0, "Category"; next }
    { if ($b == "" || $b == "-") { print $0, "-"; next }
      delete seen; out = ""
      n = split($b, e, "; ")
      for (j = 1; j <= n; j++) {
          lin = e[j]; sub(/ \([0-9]+\)$/, "", lin); gsub(/^[ \t]+|[ \t]+$/, "", lin)
          if (lin == "") continue
          c = (lin in cat) ? cat[lin] : "UNMAPPED"
          if (c == "UNMAPPED") miss++
          if (!(c in seen)) { seen[c]; out = (out == "" ? c : out ";" c) }
      }
      print $0, (out == "" ? "-" : out) }
    END { if (miss) print "WARNING: " miss " lineage(s) without a category" > "/dev/stderr" }
' dbcan_1071/unique_biomes_aggregated.tsv dbcan_1071/overview_2_substrates_group_biomes.tsv \
  > dbcan_1071/overview_2_substrates_group_biomes_category.tsv.tmp \
  && mv dbcan_1071/overview_2_substrates_group_biomes_category.tsv.tmp dbcan_1071/overview_2_substrates_group_biomes_category.tsv
```

Categories are listed in the order of the their biomes and separated by `;`.
Expected: 9,557,523 of 9,762,736 CAZymes (97.9%) in at least one habitat category; 205,213 only in excluded lineages.


Then count full-length MGnify proteins per biome lineage and habitat category, and express CAZymes as a percentage of them. Get full-length protein IDs (needs internet, run inside `screen`):

```bash
python3 scripts/fetch_full_length_ids.py
```

Reads only the `protein_id` and `full_length` columns of `mgy_protein_sequences.parquet` (MGnify Proteins 2026_07) directly from EBI, without downloading the sequences. Resumable; delete `full_length_parts/` afterwards.
Output: `full_length_ids.parquet` (expected: 1,026,207,045 IDs). Calculate protein totals and percentages:

```bash
python3 scripts/add_protein_totals.py
```

- Output: `dbcan_1071/unique_biomes_aggregated_proteins.tsv` with columns `Biome`, `Proteins`, `CAZymes`, `CAZymes %`, `Category`, `Proteins category`, `Category_CAZymes`, `Category_CAZymes %`

Proteins are counted by presence (once per lineage, once per category). MGnify lineages without CAZymes are assigned to categories with the same rules as `biome_categories.sh` and reported. 


### Extract characterised CAZymes

Keep the CAZy entries annotated with an EC number, used as a proxy for experimentally characterised enzymes:

```bash
awk '/^>/{keep = ($0 ~ /\|[0-9]+\.[0-9]+\.[0-9]+\.([0-9]+|-)/)} keep' CAZyDB.fa > cazy_characterized.faa
grep -c '^>' cazy_characterized.faa
```

- Output: `cazy_characterized.faa`

Headers like `>CAC83725.1|GT2|2.4.1.16` are kept; complete and partial EC numbers (e.g. `3.2.1.-`) both count.

Expected: 26,776 entries (16,166 unique sequences).


Count how many characterised CAZymes support each substrate group, as a measure of how well studied each group is.

```bash
./scripts/characterized_per_group.sh
```

It uses `$HOME/dbcan_db/fam-substrate-mapping.tsv` for dbCAN family, EC, substrate mapping.

- Output: `characterized_per_group.tsv` with columns:
  - `Group`: substrate group
  - `CAZymes`: predicted CAZymes in the group
  - `Characterized_proteins`: characterised entries linked to the group
  - `Characterized_sequences`: the same, counting identical sequences once (main measure)
  - `Distinct_ECs`: distinct EC numbers in the group (breadth of known activities)

Substrates found in the mapping but not among the predicted substrates are assigned in the `EXTRA_GROUPS` block of the script. The script reports how many entries could be linked to a group, and warns about any substrate without a group (can be added it to `EXTRA_GROUPS`).

Expected: 17,553 of 26,776 entries (65.6%) linked to at least one group; no `UNMAPPED` substrates.


### Map CAZymes to assemblies

Link each substrate-annotated CAZyme to the MGnify assemblies (ERZ) it was found in, and count how many assemblies contain each substrate group.

```bash
python3 scripts/make_protein_erz.py
```

- Outputs (in `dbcan_1071/`):
  - `protein_erz.tsv`: one row per CAZyme × assembly
  - `erz_list.txt`: distinct assemblies, one per line
  - `assemblies_per_group.tsv`: per group, the CAZymes, the number of distinct assemblies containing the group, and their percentage of all MGnify assemblies. The last row, `All groups`, counts assemblies with any substrate-annotated CAZyme.

 Percentages use the 51,274 assemblies of release 2026_07 (from the release's `STATS.md`).

Expected: 34,615,481 CAZyme–assembly pairs; 48,522 assemblies (94.6%) containing at least one substrate-annotated CAZyme.


### Fetch sampling locations

Retrieve the sample, study, country and geographic coordinates of each assembly from the [ENA Portal API](https://www.ebi.ac.uk/ena/portal/api/), 500 assemblies per request, needs internet access.

```bash
./scripts/fetch_ena_geo.sh
```

- Output: `dbcan_1071/erz_geo.tsv`, no header; columns: assembly, sample, study, country, location, checklist

The run is resumable: each batch is saved in `dbcan_1071/erz_geo_batches/`, and failed batches are reported. If any fail (the script exits with status 2), rerun the same command and only the failed batches are retried. The batch folder can be deleted once the run is complete.

Expected: 48,478 of 48,522 assemblies returned. 35,551 (73.3%) with a country and 31,861 (65.7%) with coordinates. ENA metadata change over time.



Then read the assembly accession and biome columns of `mgy_proteins_metadata.parquet` (MGnify Proteins 2026_07) directly from EBI without downloading the file since its ~500 GB.

Run inside a screen, needs internet access.

```bash
python3 scripts/fetch_erz_biome.py
```

- Output: `erz_biome_mgnify.tsv`, columns `assembly_accession`, `biome`, `n_occurrences`, covering all assemblies of the release
- Temporary: `erz_biome_parts/`, can be deleted after the run

Resumable: dropped connections are retried automatically and a rerun skips finished row groups.

Expected: 51,274 assemblies, each with a single biome.


Then join each CAZyme with the ENA geography of the assemblies it occurs in.

```bash
python3 scripts/add_geography.py
```

- Outputs (in `dbcan_1071/`):
  - `protein_geo_long.tsv`: one row per CAZyme × assembly with that assembly's sample, study, country, location and checklist (input for the map steps)
  - `overview_2_substrates_group_biomes_category_geo.tsv`: the CAZyme table with these columns appended:
    - `assemblies`, `sample_accession`, `study_accession`, `checklist`: distinct values, `;`-separated
    - `country`, `location`: each value with its number of assemblies, most frequent first, e.g. `USA: Dallas, Texas (2); Cameroon (1)`
    - `n_assemblies`, `n_with_country`, `n_with_location`
  - `erz_missing.txt`: assemblies not returned by ENA


Expected: 7,405,393 of 9,762,736 CAZymes (75.9%) with at least one assembly with coordinates; 44 assemblies not returned by ENA.


Then add each assembly's biome and category to the long CAZyme–assembly table, so every row has one CAZyme, one assembly, one location, one biome and one category.

```bash
python3 scripts/add_assembly_biome.py
```

- Output: `dbcan_1071/protein_geo_biome_long.tsv`, the long table with `biome` and `category` columns added (input for the maps)

Expected: all 34,615,481 rows with a biome and no `UNMAPPED` categories; 24,563,782 rows (71.0%) with a biome and coordinates, covering 7,405,393 mappable CAZymes.


Then count distinct CAZymes per habitat category and 1° grid cell, as input for the world maps.

```bash
python3 scripts/map_points_biome.py
```

- Output: `dbcan_1071/map_points_biome.tsv`, one row per map dot, with columns:
  - `panel`: the map the dot belongs to (Host-associated, Aquatic, Engineered, Terrestrial, from the top of the MGnify biome lineage)
  - `category`: habitat category (dot colour)
  - `category_rank`: the category's rank within its panel by number of CAZymes (legend order)
  - `lat`, `lon`: centre of the grid cell (dot position)
  - `cazymes`: distinct CAZymes of that category in that cell (dot size)

Each dot is one grid cell for one category; a cell with samples from several categories gets one dot per category. A CAZyme counts once per cell and category, however many samples from that cell contain it. Rows in the `Excluded` category or without valid coordinates are left out. The script prints the number of CAZymes and dots per panel and category.


### Figure 1: CAZymes per habitat (A) and sampling locations (B)

Count distinct CAZymes per habitat category and per habitat type (host-associated, aquatic, engineered, terrestrial), as input for the Sankey diagram.

```bash
python3 scripts/make_sankey_tsv.py
```

- Outputs (in `dbcan_1071/`):
  - `sankey.tsv`: `panel`, `category`, `cazymes` (distinct CAZymes per category)
  - `panel_totals.tsv`: `panel`, `cazymes` (distinct CAZymes per habitat type; a CAZyme in several categories of the same type counts once)

`Excluded` and unassigned categories are left out. The category to habitat type mapping is defined in the script; categories missing from it are reported.

Expected: category counts equal column 4 of `unique_biomes_aggregated.tsv`; habitat types: Host-associated 7,527,092, Aquatic 1,585,286, Engineered 440,361, Terrestrial 35,991.

```bash
python3 scripts/plots/make_figure1.py
```

Requires python packages `matplotlib`, `cartopy`, `pandas` and `Pillow`. Cartopy downloads coastline data on first use (internet is needed here).

`make_figure1.py` runs `plot_sankey.py` (panel A), measures its height, runs `plot_biome_maps.py` at the same height (panel B, stacked maps), and joins both with the letters A and B. Outputs in `figures/`:
- `figure1.png`: the full figure (300 dpi)
- `figure1_A_sankey.png`, `figure1_B_maps.png`: the panels separately

### Substrate composition per habitat

Overlapping-bar plot of CAZymes per substrate group in each habitat category.

```bash
python3 scripts/plots/plot_biome_substrate_stacked.py
```

- Outputs:
  - `figures/biome_substrate_overlap.png`
  - `dbcan_1071/biome_substrate_counts.tsv`: CAZymes per habitat category and substrate group
  - `dbcan_1071/biome_substrate_share_pct.tsv`: % of each substrate group found in each category

Each bar is drawn from 0 to its own count, so the top of each colour marks its count. Numbers on the bars give the % of that substrate group found in the habitat, `n` is the number of distinct CAZymes per category. 

Calculate how strongly each substrate group is over- or under-represented in each habitat category, relative to the habitat's size, and draw the result as a heatmap.

```bash
python3 scripts/plots/plot_enrichment_heatmap.py
```

- Outputs:
  - `figures/biome_substrate_enrichment_heatmap.png`
  - `dbcan_1071/biome_substrate_enrichment.tsv`: enrichment ratios, habitat × substrate group
  - `dbcan_1071/biome_substrate_enrichment_long.tsv`: one row per habitat and group with CAZymes, the habitat's share of the group (%), the habitat's share of all assignments (%), enrichment and log2 enrichment

Enrichment = (habitat's share of the substrate group) / (habitat's share of all assignments). 1 = as expected, 4 = four times more, 0.25 = four times less. Colours show log2 enrichment (red enriched, blue depleted), capped at eight-fold (`CAP` at the top of the script); cells show the ratios.


### Taxonomy for CAZymes

**Extract the CAZyme sequences** (requires `seqkit`):

```bash
awk -F'\t' 'NR>1 {print $1}' dbcan_1071/overview_2_substrates_group_biomes_category_geo.tsv | sort -u > tax_all_ids.txt
```

```bash
sbatch scripts/extract_tax_prot.sh
```

- Inputs: `tax_all_ids.txt` (CAZyme IDs), `chunks_1071/*.faa.gz`
- Outputs: `tax_proteins.faa.gz`, `tax_prot_chunks/` (chunks of 1,000,000 sequences)

Expected: 9,762,736 IDs and sequences, in 10 chunks (9 × 1,000,000 + 762,736).


**Classify with MMseqs2** (GTDB database at `~/mgnify/gtdb/gtdb`, or set `DB=`):

```bash
sbatch scripts/mmseqs_prot_array.sh
```

Array of 10 tasks (one per chunk, 5 at a time); finished chunks are skipped on resubmission.
Output: `tax_prot_out/chunk_NN/result_lca.tsv`

**Merge the results**

```bash
cat tax_prot_out/chunk_*/result_lca.tsv > tax_prot_lca.tsv.tmp && mv tax_prot_lca.tsv.tmp tax_prot_lca.tsv
```

**Add the taxonomy to the CAZyme table**

```bash
srun --partition=cpu --cpus-per-task=1 --mem=24G --time=00:20:00 \
  awk -f scripts/add_taxonomy.awk tax_prot_lca.tsv \
      dbcan_1071/overview_2_substrates_group_biomes_category_geo.tsv \
  > dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy.tsv
```


**Phylum summary** count CAZymes per phylum from the `taxonomy` with the following:
```bash
awk -F'\t' 'NR>1 {
    t = $(NF-1); p = "-"
    if (match(t, /p_[^;]+/)) p = substr(t, RSTART + 2, RLENGTH - 2)
    if (t == "unclassified" || t == "root") p = t
    n[p]++
} END {
    for (k in n) printf "%s\t%d\n", k, n[k]
}' dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy.tsv | sort -t$'\t' -k2,2nr > /tmp/phylum_counts.tsv

awk -F'\t' -v total=9762736 '
    NR==FNR { if ($1 != "-" && $1 != "root" && $1 != "unclassified") classified += $2; next }
    FNR==1  { printf "%-28s %12s %8s %11s\n", "Phylum", "CAZymes", "% all", "% phylum+" }
    {
        ph = ($1 == "-" || $1 == "root" || $1 == "unclassified") ? "n/a" : sprintf("%.2f%%", 100 * $2 / classified)
        name = ($1 == "-") ? "(domain only)" : $1
        printf "%-28s %12\047d %7.2f%% %11s\n", name, $2, 100 * $2 / total, ph
    }' /tmp/phylum_counts.tsv /tmp/phylum_counts.tsv
```

### Phylum contributions to substrate groups per habitat

Dot plot of substrate-group enrichment for the seven main phyla within each habitat category.

```bash
python3 scripts/plots/plot_habitat_phylum_dotplot.py
```

- Outputs:
  - `figures/habitat_phylum_substrate_dotplot.png`
  - `dbcan_1071/habitat_phylum_substrate_enrichment.tsv`: one row per habitat, phylum and substrate group, with CAZymes, the group's share of the phylum's assignments, its share among the rest of the habitat, enrichment (and log2), the phylum's share of the group (%), and the habitat's distinct CAZymes

Within each habitat, each phylum is compared with all other CAZymes of that habitat. Dot colour = log2 enrichment (capped at 8-fold); dot area = the phylum's share of the habitat's CAZymes in that substrate group. Phyla are those with >1% of CAZymes classified to phylum (`PHYLA` in the script).


### Sequence novelty: identity to characterised and known CAZy proteins

**Database of characterised CAZy entries** (needs `diamond`):

```bash
diamond makedb --in cazy_characterized.faa -d cazy_characterized
```

**Nearest characterised and nearest known CAZy protein for each CAZyme** (needs `diamond` and `seqkit`. Submit from the project folder as always):

```bash
sbatch scripts/novelty_array.sh
```

Array of 10 tasks (one per chunk in `tax_prot_chunks/`), each running two DIAMOND blastp `--ultra-sensitive` searches with the best hit only: against `cazy_characterized.dmnd` (whole chunk) and against `~/dbcan_db/CAZy.dmnd` (in batches of 25,000, `BATCH`). DIAMOND's temporary files go to `novelty_tmp/` (`LOCAL_TMP`), one subfolder per task, deleted when it ends. Finished chunks are skipped on resubmission. Output: `novelty_out/chunk_NN/char_hits.tsv` and `known_hits.tsv`. Then merge:

```bash
cat novelty_out/chunk_*/char_hits.tsv  > novelty_char_hits.tsv.tmp  && mv novelty_char_hits.tsv.tmp  novelty_char_hits.tsv
cat novelty_out/chunk_*/known_hits.tsv > novelty_known_hits.tsv.tmp && mv novelty_known_hits.tsv.tmp novelty_known_hits.tsv
```

**Add identity columns to the CAZyme table:**

```bash
srun --partition=cpu --cpus-per-task=1 --mem=48G --time=20:00:00 \
  awk -f scripts/add_identity.awk novelty_char_hits.tsv novelty_known_hits.tsv \
      dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy.tsv \
  > dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity.tsv
```

Adds `Char_hit`, `Char_identity`, `Char_qcov`, `Char_scov`, `Known_hit`, `Known_identity`, `Known_qcov`, `Known_scov` (`-` = no hit).
Expected: `CAZymes: 9762736; with a characterised hit: 9520789; with a known hit: 9761973`.

**Plot identity classes per substrate group:**

```bash
python3 scripts/plots/plot_identity_classes.py
```

Outputs `figures/identity_classes.png` and `dbcan_1071/identity_classes_by_group.tsv` (% per identity class). Groups are ordered by the share with ≥70% identity to a characterised enzyme.

### Predicted structures (ESM Metagenomic Atlas)

**Atlas metadata:**

```bash
aria2c -x 8 -s 8 -c --dir="$HOME/mgnify/esmatlas" \
  https://dl.fbaipublicfiles.com/esmatlas/v2023_02/metadata-rc2.parquet
```

**Which CAZymes have a structure** (DuckDB; on a compute node):

```bash
srun --partition=cpu --cpus-per-task=8 --mem=32G --time=00:30:00 python3 scripts/esm_coverage.py
```

Outputs `esmatlas_cazymes.tsv` (Atlas metadata for the CAZymes found in the Atlas) and `esm_hq_ids.txt` (IDs with pLDDT > 0.7 and pTM > 0.7).
Expected: 1,057,123 of 9,762,736 CAZymes in the Atlas (10.8%); 851,428 high-confidence (8.7%).

**Download the structures** (needs internet and a Biohub API key; on the login node inside `screen`):

Save your key once, privately:

```bash
read -rs -p "Biohub API key: " k && echo "$k" > ~/.biohub_api_key && chmod 600 ~/.biohub_api_key && unset k
```

Then:

```bash
JOBS=6 DELAY=0.2 bash scripts/fetch_esm_structures.sh
```

Downloads each structure through the Biohub API. Resumable so rerun to continue or retry. IDs the archive does not have (HTTP 404, or an empty structure) are listed in `unavailable.txt`; temporary failures in `failed.txt`. Logs: `progress.log`, `http_errors.log`.
Expected: 848,496 of 851,428 structures retrieved (99.7%).

**Add structure information to the CAZyme table:**

```bash
srun --partition=cpu --cpus-per-task=1 --mem=24G --time=00:20:00 \
  awk -f scripts/add_structure.awk esm_done_ids.txt esmatlas_cazymes.tsv \
      dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity.tsv \
  > dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure.tsv
```

Adds `Structure` (yes/no), `ESM_pLDDT` and `ESM_pTM` (`-` if not in the Atlas).

**Structure coverage per habitat and substrate group:**

```bash
python3 scripts/structure_coverage.py
```

Reads the structure IDs from `esm_done_ids.txt` (or lists the PDB files in `esm_subchunks/` if that file is missing) and the CAZyme table, and writes:
- `dbcan_1071/structure_coverage_by_habitat.tsv`: `Habitat`, `Structures`, `Percent`
- `dbcan_1071/structure_coverage_by_substrate_group.tsv`: `Substrate_group`, `Structures`, `Percent`

`Percent` = CAZymes with a structure / all CAZymes of that habitat or group × 100; a CAZyme in several habitats or groups counts in each.


### Predicted enzyme properties (EnzymeSifter)
**Split the structures into subsets** of about 1,000 for parallel processing, and list them:

```bash
# <the commands used to create esm_subchunks/sub_NNNN and sub_list.txt>
```

**Run stage 2, one array task per subset:**

```bash
cd ~/EnzymeSifter
sbatch --array=1-850%15 stage2_array.sbatch
ls runs/cazymes/sub_*/predictions_output/.done | wc -l      # 850 when finished
```

**Merge the predictions:**

```bash
cd ~/EnzymeSifter/runs/cazymes
awk 'FNR==1 && NR!=1 {next} {print}' sub_*/predictions_output/all_predictions.tsv > ~/cazymes/all_predictions.tsv
wc -l < ~/cazymes/all_predictions.tsv                       # 97,713 lines
```

**Add the predictions to the CAZyme table:**

```bash
cd ~/cazymes
srun -p cpu -c 1 --mem=16G -t 01:00:00 \
  awk -f scripts/add_predictions.awk all_predictions.tsv \
      dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure.tsv \
  > dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure_predictions.tsv
```
**Confirmation rate and predictions per substrate group:**

```bash
cd dbcan_1071
bash predictions_per_group.sh
```

Writes `predictions_per_group.tsv`: `Substrate_group`, `Structures` (CAZymes of that group with a predicted structure), `With_predictions` (of these, confirmed as enzymes by EnzymeSifter and given predicted properties) and `Percent_with_predictions`.

**Predicted solubility per group:**

```bash
python3 scripts/plots/plot_solubility.py
```

Reads the predictions table and writes `figures/solubility_by_substrate.png` and `solubility_by_substrate.tsv` (percentage of each group's CAZymes in the classes).
Expected: 29,815 of 97,712 CAZymes (30.5%) with a predicted solubility of at least 0.69. 

**Keep only distinct CAZymes predicted to be soluble (≥ 0.69):**
```bash
awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) if ($i=="Pred_solubility") c=i
                   if (!c) {print "no Pred_solubility column" > "/dev/stderr"; exit 1}
                   print; next}
            $c != "-" && $c+0 >= 0.69 {n++; print}
            END {printf "kept %d CAZymes with solubility >= 0.69\n", n > "/dev/stderr"}' \
    dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure_predictions.tsv \
  > dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure_predictions_0.69.tsv.tmp \
  && mv dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure_predictions_0.69.tsv.tmp \
        dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure_predictions_0.69.tsv
```

**Predicted properties per habitat category:**

```bash
bash scripts/predictions_per_biome.sh
```

Writes `dbcan_1071/predictions_per_biome.tsv`: for each predicted property (`Pred_pH_opt`, `Pred_Topt_C`, `Pred_Tm_C`) and each habitat category, the number of CAZymes with a prediction and the median.
Expected: median Tm highest in thermal springs (63.9 °C), lowest in aquaculture (56.8 °C).

**Share of CAZymes near certain pH:**

```bash
awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) if ($i=="Pred_pH_opt") c=i
                   if (!c) {print "no Pred_pH_opt column" > "/dev/stderr"; exit 1}
                   next}
            $c != "-" && $c != "" { v = $c + 0; n++
                                    if (v >= 7 && v < 8) in78++
                                    if (v < 5 || v > 9) out59++ }
            END { printf "CAZymes with a pH prediction: %d\n", n
                  printf "between pH 7 and 8: %d (%.1f%%)\n", in78, 100*in78/n
                  printf "outside pH 5-9:    %d (%.2f%%)\n", out59, 100*out59/n }' \
  dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure_predictions.tsv
```

Expected: 97,712 predictions; 77.8% between pH 7 and 8; 0.10% outside pH 5–9.

**10. Share of thermostable CAZymes per category:**

```bash
awk -F'\t' 'NR==1 {for (i=1; i<=NF; i++) {if ($i=="Pred_Tm_C") t=i; if ($i=="Category") b=i}
                   if (!t || !b) {print "missing Pred_Tm_C or Category column" > "/dev/stderr"; exit 1}
                   next}
            $t != "-" && $t != "" {
                v = $t + 0
                n = split($b, B, ";")
                for (i = 1; i <= n; i++) {
                    gsub(/^[ \t]+|[ \t]+$/, "", B[i])
                    if (B[i] == "" || B[i] == "-" || B[i] == "Excluded" || B[i] == "UNMAPPED") continue
                    c[B[i]]++; if (v >= 70) h[B[i]]++ } }
            END { printf "Category\tCAZymes\tTm>=70C\tPercent\n"
                  for (k in c) printf "%s\t%d\t%d\t%.1f\n", k, c[k], h[k]+0, 100*(h[k]+0)/c[k] }' \
  dbcan_1071/overview_2_substrates_group_biomes_category_geo_taxonomy_identity_structure_predictions.tsv \
  | { read -r hdr; echo "$hdr"; sort -t$'\t' -k4,4gr; } | column -t -s$'\t'
```

Expected: highest thermal springs 26.5%, lowest mammalian digestive system 2.8%.

