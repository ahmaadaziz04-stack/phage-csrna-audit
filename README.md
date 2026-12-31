# phage-csrna-audit

Comparative discovery of candidate structured RNAs in complete phage genomes,
with statistical power recorded from the start.

This repository holds the compute half of the project: the clustered
intergenic regions and the workflow that runs CMfinder over them. The audit of
the published catalogue, the manuscript and the figures live elsewhere.

## What is here

| Path | Contents |
|---|---|
| `clusters/` | 6,743 clusters of homologous intergenic regions, each with at least 4 distinct genomes, built from 5,237 complete RefSeq *Caudoviricetes* genomes |
| `scripts/run_shard.py` | Runs CMfinder over one shard of the clusters |
| `.github/workflows/cmfinder.yml` | Fans the work out over 20 parallel runners |
| `environment.yml` | CMfinder 0.4, Infernal and R-scape from bioconda |

## Why the clusters are ordered largest-first

Covariation is only interpretable where the alignment has the statistical
power to show it. In the published catalogue the median alignment holds 8
sequences, and about 20 are needed before nine alignments in ten contain any
base pair with detectable power. Of the 6,743 clusters here, 681 hold 20 or
more sequences, and those are the ones that can carry a real result, so the
workflow deals them out first.

CMfinder's cost grows roughly as the cube of the number of sequences, so each
cluster is subsampled to 50 before CMfinder sees it.

## Running it

Start the workflow from the Actions tab, or:

```
gh workflow run cmfinder.yml -f nshards=20
```

A smoke job installs the toolchain and runs the three largest clusters first;
the 20 shards only start once it passes. Each shard uploads its motifs as an
artifact.

## Next step

R-scape with `--outdir` on every motif file, recording per alignment: the
number of sequences, alignment length, average identity, base pairs, covarying
pairs, and the number of pairs with power at 0.10 and 0.20. That table, not the
motif count, is the result.
