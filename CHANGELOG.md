# ebi-metagenomics/mgnifams: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v4.0.0 - [2026/11/30]

### `Breaking`

- [#82](https://github.com/EBI-Metagenomics/mgnifams/pull/82) - Default mode (`run_mgnifams_pipeline`) takes exactly one samplesheet row, as the other modes: the domain and biome lookups use that row's parquets.
- [#76](https://github.com/EBI-Metagenomics/mgnifams/pull/76) - Default mode (`run_mgnifams_pipeline`) input: the samplesheet takes either a sliced protein FASTA (`protein_input`, `.fa`/`.fasta`/`.faa`, optionally `.gz`) or the MGnify proteins sequences parquet (`mgnify_proteins_sequences`, Pfam slicing by `EXTRACT_UNANNOTATED_PARQUET_SLICES`, as `update_mgnifams`), and `mgnify_proteins_clusters` and `mgnify_proteins_pfam` on every row. The `sequence_explorer_protein` CSV input is removed with `BZ2_UNCOMPRESS`, `EXTRACT_UNANNOTATED_FASTA`, `EXTRACT_UNANNOTATED_SLICES`, `bin/extract_unannotated_slices.py` and the params `--fasta_input_mode`, `--compress_mode` and `--input_csv_chunk_size`.
- [#78](https://github.com/EBI-Metagenomics/mgnifams/pull/78) - Default-mode family generation runs on nf-core `mgnifam/generatefamilies` (mgnifam 4.1.0, [#68](https://github.com/EBI-Metagenomics/mgnifams/issues/68)) with the input FASTA's `HMMER_ESLSFETCHINDEX` index, in place of `GENERATE_FAMILIES` (`bin/generate_families.py`); the eight `--mgnifams_*` generation params reach it unchanged. `generate_families/families/family_metadata.csv` gets mgnifam's header, the one `update_mgnifams` already writes: `family_id,converged,seed_msa_size,full_msa_size,rep_protein,rep_region,rep_length,consensus_length,rep_sequence,consensus_sequence`. Pooling reads mgnifam's per-chunk names and gzip artifacts and publishes the pooled HMMs, MSAs and representatives decompressed, under the same names as before.
- [#79](https://github.com/EBI-Metagenomics/mgnifams/pull/79) - `--hook_url` (Slack / Teams run notifications) is removed, with `assets/adaptivecard.json` and `assets/slackreport.json`: the updated nf-core `utils_nfcore_pipeline` no longer ships `imNotification`.
- [#80](https://github.com/EBI-Metagenomics/mgnifams/pull/80) - Redundancy from mgnifam `compute_clans` ([#73](https://github.com/EBI-Metagenomics/mgnifams/issues/73)): a pair of generated families is redundant when both its protein-accession Jaccard (`--redundant_score_threshold`, 0.95) and its residue Jaccard (new `--redundant_residue_threshold`, 0.95) reach their thresholds; families are visited from largest to smallest (`full_msa_size`; equal sizes: the name that sorts first is kept), and each kept family drops its redundant neighbours (`SELECT_NONREDUNDANT_FAMILIES`, `bin/select_nonredundant_families.py`). Replaces the representative hmmsearch, the same-representative rule and `IDENTIFY_REDUNDANT_FAMS`. `--redundant_length_threshold` and `--similarity_score_threshold` are removed, with the `similarity_mqc.csv` output and its MultiQC section.

| Old parameter                  | New parameter                   |
| ------------------------------ | ------------------------------- |
| `--fasta_input_mode`           |                                 |
| `--compress_mode`              |                                 |
| `--input_csv_chunk_size`       |                                 |
| `--redundant_length_threshold` |                                 |
| `--similarity_score_threshold` |                                 |
| `--hook_url`                   |                                 |
|                                | `--redundant_residue_threshold` |

### `Added`

- Runs now write the execution trace, timeline, report and DAG to `pipeline_info/` (`execution_trace_<timestamp>.txt` etc.): the nf-core template's `trace`, `timeline`, `report` and `dag` blocks were missing from `nextflow.config`, so runs recorded no per-task times. Task hashes do not change; `-resume` keeps the cache.
- [#84](https://github.com/EBI-Metagenomics/mgnifams/pull/84) - `generate_families/multi_hits.tsv`: per family, its full-MSA regions, full-length regions, single full / partial proteins, and proteins with several regions classified as split, tandem, mixed or partial repeat, with copy counts (`CLASSIFY_MULTI_HITS`, `bin/classify_multi_hits.py`, `--query_result_chunks` families per task).
- [#82](https://github.com/EBI-Metagenomics/mgnifams/pull/82) - Default mode computes the members' domain architectures and biomes from the samplesheet's Pfam and clusters parquets, as `update_mgnifams` (`SPLIT_FAMILY_MEMBERS`, `BUILD_PARQUET_DOMAIN_QUERIES`, `PARSE_DOMAINS`, `BIOMES_FROM_PARQUET`; `domain_results/`, `biome_results/`), and writes `generate_families/update_info.csv` with `update_mgnifams`' keys plus `afdb_computed`, `hmmsearch_z` and `delta_type,new_families`, for the DB build.
- [#81](https://github.com/EBI-Metagenomics/mgnifams/pull/81) - Default mode writes `generate_families/families.tsv.gz`: one `new` row per family, every release column from `--mgnifams_release` / `--mgnify_proteins_release` (`export_families_tsv.py` without `--previous`).
- [#80](https://github.com/EBI-Metagenomics/mgnifams/pull/80) - The release's clans: a second `compute_clans` run over the kept families (mgnifam defaults, named by `--mgnifams_release`) publishes `generate_families/clans.tsv.gz` and `clan_edges.tsv.gz`, tab-separated as on the FTP (`FORMAT_CLANS`); logs and summaries under `generate_families/clans/` and `remove_redundancy/`.
- [#76](https://github.com/EBI-Metagenomics/mgnifams/pull/76) - `bin/slice_protein.py`: the shared `sliceProtein`, with a `start` offset so slices of slices keep protein coordinates.
- [#77](https://github.com/EBI-Metagenomics/mgnifams/pull/77) - Optional samplesheet column `mgnifam_regions` (a folder of MGnifam region files, `refined_families.tsv` format): `MASK_MGNIFAM_REGIONS` (`bin/mask_mgnifam_regions.py`, 256 hash buckets) cuts every region out of the input FASTA before clustering, keeping whole-protein coordinates; published as `setup_clusters/mgnifams_input.fa`.
- [#76](https://github.com/EBI-Metagenomics/mgnifams/pull/76) - Default test inputs `assets/data/mgnifams_test_input.fa.gz`, `mgnifams_test_clusters.parquet` and `mgnifams_test_pfam.parquet`, made once from the removed CSV test file.

### `Changed`

- End-to-end nf-tests read local database paths from the config that `MGNIFAMS_TEST_CONFIG` points to (`tests/nextflow.config`), instead of edits to `conf/test*.config`; `samplesheet_update_mgnifams.csv` holds repo-relative paths and its test writes an absolute copy.
- [#83](https://github.com/EBI-Metagenomics/mgnifams/pull/83) - HH-suite Pfam model hits (`EXPORT_MODEL_PFAMS`, `mgnifam_model_pfams.csv`) keep only hits spanning at least `--query_hmm_length_threshold` (0.8) of the Pfam template HMM, as hmmsearch hits already do ([#69](https://github.com/EBI-Metagenomics/mgnifams/issues/69)).
- [#81](https://github.com/EBI-Metagenomics/mgnifams/pull/81) - Default-mode hmmsearch `-Z` (Pfam, FunFams) is the cumulative family count, `starting_id - 1` plus this release's families, as `annotate_not_updated` and `update_mgnifams` use the release's whole family count.
- [#78](https://github.com/EBI-Metagenomics/mgnifams/pull/78) - `mgnifam/updatefamilies` bumped to mgnifam 4.1.0 (no change to `update_families`).
- [#79](https://github.com/EBI-Metagenomics/mgnifams/pull/79) - nf-core modules and subworkflows updated to nf-core/modules master (2026-11-20): container references only for the modules; `utils_nfschema_plugin` needs nf-schema 3.0.0 (bumped from 2.7.2) and gains `--help`; software versions in `nf_core_pipeline_software_mqc_versions.yml` stay strings (`sed: '4.7'`).
- [#78](https://github.com/EBI-Metagenomics/mgnifams/pull/78) - `EXTRACT_UNIQUE_CLUSTER_REPS` and `POOL_NONREDUNDANT_FAMILIES` stubs emit one representative and one pooled family, so the default `-stub-run` runs to the end.

### `Removed`

- [#78](https://github.com/EBI-Metagenomics/mgnifams/pull/78) - `COUNT_SEED_MSA_SIZES` and `EXPORT_MGNIFAMS`'s `seed_sizes` input: seed size and HMM length come from mgnifam's metadata; `bin/export_mgnifams.py` reads only mgnifam's header.

### `Fixed`

- Tasks run with `bash -C -e -u -o pipefail`, the nf-core template's `process.shell`: a command that fails before a pipe now fails the task. Before, only the pipe's last command counted, so a killed command could leave a passed task with short output: `CALCULATE_CLUSTER_DISTRIBUTION` published a header-only MultiQC table after an out-of-memory kill. It now counts cluster sizes as a stream (`cut | uniq -c` over the clustering TSV, grouped by representative) instead of holding every representative in memory, and `FILTER_EXPORT_DOMTBL` accepts a domain table with no hits. The shell is not part of the task hash: `-resume` re-runs only these two modules, the s4pred parser below with `EXPORT_MGNIFAMS`, and MultiQC, all of which only feed published files.
- `PARSE_DOMAINS` re-ran in full on every `-resume` (default mode and `update_mgnifams`): each of the parallel `BUILD_PARQUET_DOMAIN_QUERIES` tasks writes the same `pfam_mapping.tsv`, and `.first()` took whichever task emitted first. Cached tasks emit in no fixed order, so the mapping's work-dir path, and with it every `PARSE_DOMAINS` task hash, changed between runs. The mapping is now taken from the chunk whose id sorts first. Outputs were not affected: the files are identical.
- `structures/esmfold/scores/`: the CPU rerun of the representatives that failed on the GPU names its chunks from 1, as the GPU chunks, so its score files overwrote GPU chunks 1, 2, … there. They are now published as `cpu_<chunk>_scores.txt`. Only the published copies were affected: `pdb_scores.csv` is built from the work-dir files.
- `PREDICT_STRUCTURES` merges the GPU and CPU ESMFold outputs with `mix` instead of `concat`. When the GPU channel was empty, `concat` could abort the run at start with `ArrayIndexOutOfBoundsException` (nextflow-io/nextflow#8041).
- `annotation/reps/s4pred/composition.csv` rows are in file-name order: `parse_s4pred_to_feature_viewer.py` wrote them in `os.listdir` order, which depends on the filesystem, so the same run gave a different file on another machine.
- Default-mode family IDs no longer change between identical runs: `CHUNK_CLUSTERS` kept the MMseqs2 clustering TSV's row order, which changes from run to run, so mgnifam numbered a chunk's families (and read their members) in a different order each time. `EXTRACT_UNIQUE_CLUSTER_REPS` now writes the representatives sorted, and each chunk is sorted by representative, then member with the representative first. `mgnifam_model_pfams.csv` rows are now in family-file order too. The default nf-test now snapshots the families, MSAs, HMMs, domain and biome results.
- `EXPORT_MODEL_PFAMS` (`mgnifam_model_pfams.csv`): a `template_hmm` with a template length of 1,000 or more was cut (`1180-1269(1271`, `4-51 (1271`) by a fixed-column read of the `.hhr` summary since pipeline 2.0.0, and the template-coverage filter of [#83](https://github.com/EBI-Metagenomics/mgnifams/pull/83) failed on it. The columns are now read as tokens; `template_hmm` is `start-end (length)` in every row.

### `Dependencies`

| Tool      | Previous version | New version |
| --------- | ---------------- | ----------- |
| mgnifam   | 4.0.0            | 4.1.0       |
| nf-schema | 2.7.2            | 3.0.0       |
| pyhmmer   | 0.11.1           |             |
| pyfamsa   | 0.6.0            |             |
| pytrimal  | 0.8.2            |             |

## v3.1.0 - [2026/11/18]

### `Added`

- New `--mode annotate_not_updated`: re-annotates the not-updated families of a finished update (`status` `not_updated` in its `families.tsv.gz`) from their previous representatives and structures, with the current Pfam, FunFam, Foldseek, s4pred and DeepTMHMM. Everything is published under `annotate_not_updated/` (subworkflow `ANNOTATE_FAMILY_SUBSET`, module `SELECT_FAMILY_SUBSET`). New samplesheet columns `reps_fasta` and `structures`. The mode needs a `slurm` profile, where AlphaFoldDB is searched.
- `--mode post_update_mgnifams_update_db` on an `annotate_not_updated/` folder builds an annotation-only delta database (`update_info` `annotation_only=true`): s4pred, TM, Pfam, FunFam and Foldseek results only, with no structure, domain or biome blobs.
- `assets/sql/merge_update_delta.sql` merges annotation-only deltas: the representative, size, structure, domain and biome columns are kept, and no `release_history` row is written. An annotation-only delta without the AlphaFoldDB search (`afdb_computed` not `true`) is rejected, because it replaces all fold rows. The update-delta merge is unchanged.
- `BIOMES_FROM_PARQUET` subworkflow and `BUILD_PARQUET_BIOME_QUERIES` module: biome distributions from the clusters parquet's `cluster_rep_biomes`, one entry point for `update_mgnifams` and later biome rebuilds. `PARSE_BIOMES` takes biome lineages when no `biome_mapping` is given, and fails on biome-ID query results then.
- New `--mode rebuild_biomes`: recomputes the biome distributions of a finished update's families (its `update_families/refined_families.tsv`) from the clusters parquet with `BIOMES_FROM_PARQUET`, without resuming the update, and publishes `biome_results/`. `SPLIT_FAMILY_MEMBERS` cuts the member list into about `--family_query_chunks` chunks of whole families. New samplesheet column `refined_families`. An `update_mgnifams` outdir is refused as `--outdir`.
- `post_update_mgnifams_update_db` takes an optional samplesheet column `biome_results` (a `rebuild_biomes` output) that replaces `<results_folder>/biome_results` and sets `biome_computed=true` in the delta. The merge is unchanged.
- `update_mgnifams` takes the optional samplesheet columns `reps_fasta` and `structures` (the previous release's representatives and `<family_id>.pdb` structures). With both set, it also re-annotates its own not-updated families with `ANNOTATE_FAMILY_SUBSET` under `annotate_not_updated/`. With neither set, it warns and behaves as before. Setting only one fails.
- Per-family provenance in the DB: `mgnifam` gets `status`, `not_updated_reason`, `first_release`, `model_release`, `model_proteins_release`, `members_release` and `members_proteins_release` (`assets/sql/db_schema.sqlite`, before the blobs), loaded from a release's `families.tsv.gz` after its merges by `bin/load_families_tsv.py` (one transaction; refused if the family ids differ). Existing databases are migrated once with `assets/sql/migrate_schema_family_status.sql`.
- `release_info` table (release, key, value): each release's FTP `release_manifest.json` flattened to dotted keys, loaded by `bin/load_release_manifest.py` (one transaction; refused for a release missing from `release_history` or with another date there). The 1.0 and 1.1 manifests gain `databases.pfam_profile_profile` (`Pfam 35.0`, the hhsearch model-level hits every family keeps), and 1.0 `databases.pfam_masking` (`Pfam 36.0`).
- Clan tables `mgnifam_clans` and `mgnifam_clan_edges` (indexes in `finalize_db.sql`), loaded from a release's `clans.tsv.gz` and `clan_edges.tsv.gz` by `bin/load_clans.py`, replacing the previous release's clans. One transaction; refused when a family is missing from the DB, a clan lacks exactly one representative, or the clans are not the components of the edges at the clan threshold.

### `Changed`

- `update_mgnifams` computes biomes from `mgnify_proteins_clusters` (`cluster_rep_biomes`, each member's own biomes, the 1.0 rule) instead of the MGnify proteins DB (`QUERY_MGNPROTEIN_DB`), so every updated family gets biomes from the release it was built on and `update_info.csv` always has `biome_computed,true`. The clusters parquet must have `cluster_rep_biomes`. `mgnprotein_db_config` is deprecated for this mode and ignored with a warning; `update_mgnifams_db` still uses it. `mgnprotein_db_query/` is no longer published by `update_mgnifams`.
- Pfam and FunFam `hmmsearch` of the representatives take `-Z` from `meta.z` when it is set: the number of families of the release, so a search of a subset of the representatives reports E-values on the same base as a whole-release search. `ANNOTATE_REPS` builds the `hmmsearch` inputs from the FASTA channel's `meta`.
- `update_mgnifams` runs Pfam and FunFam `hmmsearch` with `-Z` = the number of families in `mgnifams_families`, so updated and re-annotated families share one E-value base.
- `EXPORT_FAMILIES_TSV` stub copies the previous `families.tsv.gz` (it wrote an empty file), so stub runs keep real statuses.
- `export_mgnifams.py` takes the structure scores (`--structure_scores`) as optional, and accepts metadata with only `family_id`.
- The SQL files moved to `assets/sql/` (`db_schema.sqlite`, `finalize_db.sql`, `merge_update_delta.sql`, `migrate_schema_seed_size_tmscores.sql`) and the samplesheets to `assets/samplesheets/`. Update the paths in hand-run `sqlite3` commands and in custom samplesheets that use the raw GitHub URL of `db_schema.sqlite`.
- `--pfam_path`, `--funfams_path` and `--foldseek_db_path` are required only by the modes that search them (`run_mgnifams_pipeline`, `update_mgnifams`, `annotate_not_updated`). The other modes no longer need placeholder values; a searching mode without them stops before any task and names the missing ones.
- `--run_alphafold2` is marked experimental: it has only run on test data.
- The README metro map shows the update branch (stage 10 `update_mgnifams`, the delta database and stage 11 merge into the production database), and reads on dark backgrounds.

### `Fixed`

- A merged update recorded the merge date and the bare pipeline version (`3.0.0`) in `release_history`. It now records the release date given to `post_update_mgnifams_update_db` with `--release_date` (required for update deltas) and the tag form (`v3.0.0`), as the FTP `RELEASES.tsv`. Deltas built before 3.1.0 still get the merge date.
- `nextflow_schema.json` gave `--clusters_chunk_size` a default of 30 (the pipeline uses 20) and `--esmfold_params_path` a default of `null/params/*`; both now match `nextflow.config`. It no longer lists parameters the pipeline does not read (`mgnprotein_db_config_file`, `db_schema_file`, `validationShowHiddenParams`, `validationFailUnrecognisedParams`, `validationLenientMode`).
- The MultiQC report put the methods description and workflow summary sections in MultiQC's default place: `assets/multiqc_config.yml` named them `nf-core-mgnifams-*`. They now come first, as intended.

## v3.0.0 - [2026/11/02]

### `Added`

- [#66](https://github.com/EBI-Metagenomics/mgnifams/pull/66) - `update_mgnifams` searches only the MGnify90 cluster representatives, as MGnifams 1.0 did, read from the new required samplesheet column `mgnify_proteins_clusters` (`mgy_clusters.parquet`).
- [#65](https://github.com/EBI-Metagenomics/mgnifams/pull/65) - Release provenance:
  - New `release_history` table: one row per MGnifams release held by the DB (release, date, type, MGnify Proteins release, pipeline version, family counts). `assets/merge_update_delta.sql` creates it if missing and records the update release; merging the same release twice fails.
  - New `update_mgnifams` parameters `--mgnifams_release` (default `1.1`) and `--mgnify_proteins_release` (default `2026_07`), validated as `MAJOR.MINOR` and `YYYY_MM` and written to `update_info.csv`.
  - `ftp/`: draft of the versioned MGnifams FTP layout (`releases/<MAJOR.MINOR>/`, `RELEASES.tsv`, per-release READMEs and `release_manifest.json`), with 1.0 filled in from the existing release.
  - `ftp/build_update_release.sh` stages an update release for the FTP: a complete `full_msa.tar` (the refreshed alignments plus the previous release's for the families not updated), `families.tsv.gz`, `pipeline_info/` without local paths, and checksums.
- [#64](https://github.com/EBI-Metagenomics/mgnifams/pull/64) - Update mechanism and DB schema additions:
  - New `--mode update_mgnifams`: refreshes existing families against new MGnify proteins, read from the MGnify proteins sequence and Pfam parquet files, without changing their seed MSAs or HMMs. It recomputes representatives, structures, annotations, Foldseek hits, domain architectures and (with `mgnprotein_db_config`) biomes, and publishes a delta database, `db/<sample>_update.sqlite3`, holding only the successfully updated families (built by `--mode post_update_mgnifams_update_db` from the published outdir). The pipeline never modifies the production DB: `assets/merge_update_delta.sql` merges the delta in a single transaction, and the README documents it. New parameters: `--parquet_chunks`, `--hmm_chunk_size`, `--run_alphafold2`, `--colabfold_params_path`, `--af2_max_msa_seqs`, `--af2_num_recycles`.
  - `--run_alphafold2 true` also predicts each representative with ColabFold from its family full MSA (GPU). These predictions are published under `structures/alphafold2/`.
  - New `--mode post_update_mgnifams_update_db`: builds the `update_mgnifams` delta database from its outdir (`update_families/update_info.csv` records what the update computed), so the update run itself does no sqlite work.
  - New `mgnifam.seed_size` column: the number of sequences in the family seed MSA.
  - New `mgnifam.hmm_length` column: the number of HMM match states, equal to the consensus length.
  - New `mgnifam` search flags `has_pfam`, `has_funfam`, `has_model_pfam` and `has_structure` (has a Foldseek hit). `init_mgnifams_db` fills them, creates the website indexes and runs `ANALYZE` (`assets/finalize_db.sql`); `assets/merge_update_delta.sql` recomputes the flags of the updated families.
  - `mgnifam_folds` gains the Foldseek TM-scores `aln_tmscore`, `q_tmscore` and `t_tmscore`.
  - `assets/migrate_schema_seed_size_tmscores.sql` adds these columns to an existing database and backfills `seed_size` and `hmm_length`. Run it once, before the first `update_mgnifams` merge.
- `update_mgnifams` writes the new release's `update_families/families.tsv.gz` from the new samplesheet column `mgnifams_families` (the previous release's FTP `families.tsv.gz`).

### `Changed`

- `conf/base.config` sets resources for every process. The `update_mgnifams` values are the ones the MGnifams 1.1 run (MGnify Proteins 2026_07) finished with; those for AlphaFold2, the delta DB build, the aliased `HMMER_HMMSEARCH`, `MULTIQC` and `ARIA2` are estimates that have not yet run at MGnify Proteins scale.
- [#67](https://github.com/EBI-Metagenomics/mgnifams/pull/67) - nf-core modules update:
  - nf-core modules updated (new versions under `Dependencies`), plus newer `hhsuite`, `hmmer/hmmsearch`, `find/concatenate` and `pigz/uncompress` containers. These modules report their versions through topic channels.
  - `update_families/family_metadata.csv` keeps the mgnifam 4.0.0 `update_families` header: `family_id,converged,seed_msa_size,full_msa_size,rep_protein,rep_region,rep_length,consensus_length,rep_sequence,consensus_sequence` (`converged` and `seed_msa_size` are empty, as `--skip_refine` builds no seed).
- [#64](https://github.com/EBI-Metagenomics/mgnifams/pull/64) - Outputs, parameters and DB layout:
  - **Breaking:** the samplesheet `sample` must match `^[A-Za-z0-9._-]+$`.
  - `hhdb_path` is required only by the default `run_mgnifams_pipeline` mode.
  - `generate_families/families/family_metadata.csv` now starts with a header row: `family_id,full_msa_size,protein,region,length,sequence,consensus,converged`.
  - `mgnifam` columns in new databases are grouped by topic (family, representative, HMM, structure, composition, flags, blobs). Databases migrated with `assets/migrate_schema_seed_size_tmscores.sql` keep the new columns last, so select columns by name, not `SELECT *` position.
  - `mgnifam_pfams` / `mgnifam_funfams` keep only domains whose i-Evalue (the exported `e_value`) is at most `--hmmsearch_evalue_cutoff`; `hmmsearch -E` filters whole sequences only, so weak domains of a significant sequence got through. The raw `domtbl` outputs are unchanged.
  - Foldseek outputs (`annotation/structures/foldseek/pdb.m8`, `all_hits.tsv`) now start with a header row (`--format-mode 4`): `query,target,fident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits,alntmscore,qtmscore,ttmscore` (tab-separated).
  - `QUERY_MGNPROTEIN_DB` outputs (`biome_mapping.tsv`, `pfam_mapping.tsv`, `query_results/`) are published under `mgnprotein_db_query/` instead of the outdir root.
  - `IMPORT_QUERIES` imports `mgnifam.csv` by header name instead of column position, with journaling and fsync off for the throwaway build file. Only the finished database is published (`INIT_SQLITE` / `IMPORT_QUERIES` outputs no longer are).
- `foldseek/easysearch` bumped to foldseek 10.941cd33. New `--foldseek_pdb_db` (default `pdb`) and `--foldseek_alphafold_db` (default `afdb50`, was hardcoded `alphafold`) name the database subdirectories under `--foldseek_db_path`.

### `Fixed`

- `update_mgnifams` at MGnify Proteins scale: `QUERY_MGNPROTEIN_DB` held every member's metadata in memory before writing any output (no output after 2 days, close to its 280 GB), `BUILD_PARQUET_DOMAIN_QUERIES` ran out of memory and `S4PRED_RUNMODEL` ran out of time. All three now run in parallel tasks that resume independently:
  - The domain and biome queries run in `--family_query_chunks` tasks (default 20), each over whole `MGNIFAM_UPDATEFAMILIES` chunks. `QUERY_MGNPROTEIN_DB` also queries and writes one chunk of families at a time over `task.cpus` DB connections, fetching only the `b` and `p` metadata keys; `maxForks = 4` in `conf/base.config` caps the connections to the shared DB.
  - `S4PRED_RUNMODEL` runs on `--s4pred_chunk_size` representatives per task (default 1000), in both modes. Its raw output is published as `annotation/reps/s4pred/horiz_<n>/` instead of `horiz/`.
- `-stub-run` of the default mode with `--fasta_input_mode` failed: the `EXTRACT_UNIQUE_CLUSTER_REPS` stub called `python` in an image without it, so its `versions.yml` held a shell error.
- `RUN_ESMFOLD_CPU` (the CPU fallback for long sequences and CUDA OOM failures) inherited the `process_gpu` label of `RUN_ESMFOLD` and requested a GPU with `-profile gpu`. Its `accelerator` is now cleared; SLURM site configs should request GPUs with `clusterOptions = { task.accelerator ? '--gres=gpu:1' : '' }` under `withLabel: process_gpu`.
- [#64](https://github.com/EBI-Metagenomics/mgnifams/pull/64) - Bugs found while building the update mechanism:
  - [#62](https://github.com/EBI-Metagenomics/mgnifams/issues/62) - `mgnifam_pfams` / `mgnifam_funfams` `e_value` and `score` held the full-sequence values. They now hold the per-domain i-Evalue and domain score. Rows in existing databases keep the old values until their families are updated.
  - [#58](https://github.com/EBI-Metagenomics/mgnifams/issues/58), [#59](https://github.com/EBI-Metagenomics/mgnifams/issues/59) - Domain architectures placed MGnifam domains of `<mgyp>/<start>-<end>` members at the wrong start, and ordered Pfam domains by HMM position instead of their position on the protein.
  - [#61](https://github.com/EBI-Metagenomics/mgnifams/issues/61) - `init_mgnifams_db` stored empty strings instead of NULL, and failed when an optional table CSV was missing.
  - [#60](https://github.com/EBI-Metagenomics/mgnifams/issues/60), [#63](https://github.com/EBI-Metagenomics/mgnifams/issues/63) - `-stub-run` failed in `EXTRACT_ESMFOLD_SCORES`, `PARSE_CIF` and the database modes.

### `Dependencies`

| Tool                  | Previous version | New version |
| --------------------- | ---------------- | ----------- |
| mmseqs2               | 17.b804f         | 18.8cc5c    |
| foldseek              | 9.427df8a        | 10.941cd33  |
| seqkit                | 2.9.0            | 2.13.0      |
| multiqc               | 1.29             | 1.35        |
| aria2                 | 1.36.0           | 1.37.0      |
| mgnifam               |                  | 4.0.0       |
| pyarrow               |                  | 21.0.0      |
| proteinfold_colabfold |                  | 2.0.0       |

### `Internal`

- [#64](https://github.com/EBI-Metagenomics/mgnifams/pull/64) - `prek` pre-commit hooks (`prek run --all-files`); pipeline-owned files are `nextflow lint` clean.

## v2.0.0 - [2026/04/14]

### `Added`

- [#52](https://github.com/EBI-Metagenomics/mgnifams/pull/52) - Added pfam annotations for family representatives.
- [#50](https://github.com/EBI-Metagenomics/mgnifams/pull/50) - Added support for local deeptmhmm executions.
- [#48](https://github.com/EBI-Metagenomics/mgnifams/pull/48) - Added update_db workflow.
- [#47](https://github.com/EBI-Metagenomics/mgnifams/pull/47) - Added init_db workflow.
- [#45](https://github.com/EBI-Metagenomics/mgnifams/pull/45) - Added end-to-end nf-test.
- [#41](https://github.com/EBI-Metagenomics/mgnifams/pull/41) - Added funfams annotations for family representatives.
- [#37](https://github.com/EBI-Metagenomics/mgnifams/pull/37) - Added various custom MultiQC reports; family metadata, discarded clusters, family similarities.
- Updated sqlite database subworkflow, for smooth subsequent version releases.

### `Fixed`

[#54](https://github.com/EBI-Metagenomics/mgnifams/pull/54) - ESM-1b max is 1022 residues; truncated longer sequences to avoid CRF mask errors in DeepTMHMM
[#37](https://github.com/EBI-Metagenomics/mgnifams/pull/37) - MGYP protein slices for MGnifams seed MSAs, full MSAs, reps fasta and metadata are now calculated properly in the `generate_families.py` script.

### `Changed`

- [#56](https://github.com/EBI-Metagenomics/mgnifams/pull/56) - Parallelized and optimized the `parse_domains.py` script for large-scale.
- [#55](https://github.com/EBI-Metagenomics/mgnifams/pull/55) - Parallelized and optimized the `query_mgnprotein_db.py` script for large-scale.
- [#53](https://github.com/EBI-Metagenomics/mgnifams/pull/53) - Parallelized and optimized the `pool_nonredundant_families.py` script for large-scale.
- [#42](https://github.com/EBI-Metagenomics/mgnifams/pull/42) - Replaced in house `hhsuite/reformat`, `hhsuite/hhblits` and `hhsuite/hhsearch` modules with the nf-core ones.
- [#39](https://github.com/EBI-Metagenomics/mgnifams/pull/39) - Further optimizations for MGnifams main algorithm, removing unnecessary I/O operations, by @althonos
- [#37](https://github.com/EBI-Metagenomics/mgnifams/pull/37) - Added protein set Jaccard score calculation in `identify_redundant_fams.py`, for better estimation of family similarities, in addition to `hmmsearch` among families.
  Pipeline `params` moved to root `main.nf` file, and are being passed downstream to subworkflows.
- [#31](https://github.com/EBI-Metagenomics/mgnifams/pull/31) - Swapped all subprocess calls of `generate_families.py` to cythonised lib versions (pyfamsa, pyhmmer, pytrimal).
  Benchmark results: CPU usage decrease 37.6% - Memory decrease 0.36% - Job duration decrease 37.5% - I/O read decrease 90% - I/O write decrease 77.7%

### `Dependencies`

| Tool      | Previous version | New version |
| --------- | ---------------- | ----------- |
| pytrimal  |                  | 0.8.2       |
| pyhmmer   |                  | 0.11.1      |
| pyfamsa   |                  | 0.6.0       |
| biopython |                  | 1.85        |
| pandas    |                  | 2.3.2       |
| numpy     |                  | 2.3.2       |

### `Removed`

- [#42](https://github.com/EBI-Metagenomics/mgnifams/pull/42) - Removed obsolete `reformat_msa` subworkflow, since sequence regions are now calculated inside the MGnifam algorithm.

## v1.0.0 - [2024/10/01]

Initial release of ebi-metagenomics/mgnifams.

### `Added`

- Amino acid sequence clustering (mmseqs)
- Multiple sequence alignment (mafft)
- Hidden Markov Model generation (hmmer)
- Between families redundancy removal (hhsuite)
- In-family sequence redundancy removal (esl-weight)
- Flag transmembrane families (deeptmhmm)
- Model annotation against Pfams (hhsuite)
- Structure prediction (esmfold)
- Homolog detection via structural comparison (foldseek)
