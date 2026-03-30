# Data Download Instructions

All raw data is from the HMP2/IBDMDB portal: https://ibdmdb.org/results

## Files Required

### 1. Metadata
- Go to **HMP2 → Metadata → products**
- Download: `hmp2_metadata.csv`
- Save to: `data/hmp2_metadata.csv`

### 2. Metagenomics ECS (HUMAnN functional profiles)
- Go to **HMP2 → Metagenomics(MGX) → products → Merged Table**
- Download: `ecs_3.tsv.gz`
- Save to: `data/ecs_3.tsv.gz`
- Extract: `gunzip data/ecs_3.tsv.gz`
- Pre-filter to ARG-relevant ECs (saves memory):
```bash
head -1 data/ecs_3.tsv > data/ecs_arg_only.tsv
grep -P "^(3\.5\.2\.6|2\.7\.1\.|2\.3\.1\.|3\.1\.3\.|3\.6\.3\.|2\.4\.2\.|3\.1\.1\.|2\.5\.1\.15|2\.1\.1\.)" \
  data/ecs_3.tsv >> data/ecs_arg_only.tsv
```

### 3. Taxonomic Profiles (MetaPhlAn)
- Go to **HMP2 → Metagenomics(MGX) → products → Merged Table**
- Download: `taxonomic_profiles_3.tsv.gz`
- Save as: `data/hmp2_metaphlan_merged.tsv.gz`
- Extract: `gunzip data/hmp2_metaphlan_merged.tsv.gz`

## File Sizes
| File | Size |
|---|---|
| `hmp2_metadata.csv` | ~9 MB |
| `ecs_3.tsv` | ~679 MB |
| `ecs_arg_only.tsv` | ~14 MB (post-filter) |
| `hmp2_metaphlan_merged.tsv` | ~50 MB |
