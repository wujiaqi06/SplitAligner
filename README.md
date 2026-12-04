# SplitAligner

<p align="center"><img src="assets/SplitAligner_logo.png" alt="SplitAligner logo" width="720"></p>

**Make a gene-by-branch length table from your species tree and gene trees.**

**Current prerelease:** [SplitAligner v2.0.0-rc.3 / Fast 0.2.0-rc.5](https://github.com/wujiaqi06/SplitAligner/releases/tag/v2.0.0-rc.3).

<a id="splitalignerfast"></a>
<a id="run-with-splitalignerfast"></a>
<a id="quick-start"></a>
<a id="perl-run-the-complete-paired-workflow"></a>

## Choose your tool

| Tool | Choose it if | Start here |
|---|---|---|
| **SplitAlignerFast** | you want the table with one command (recommended first choice) | [Run Fast](fast/README.md) |
| **Perl workflow** | you have paired free and fixed-topology gene trees and want matched tables with full records | [Run the Perl workflow](docs/perl-quickstart.md) |
| **SplitAlignerR** | you work in R or RStudio | [Use SplitAlignerR](https://github.com/wujiaqi06/SplitAlignerR#installation) |

Each guide is complete on its own page: install, run the supplied example, then replace the file names to run your own data.

## Introduction

> On a fixed species-tree spine,\
> we ask one thing: does branch *b* still hold?
>
> Project the split:\
> If it collapses — **NA_struct**.\
> If branches fuse — **Bs1|Bs3**, **NA_fuse**.\
> If topology turns away — **NA_topo**.
>
> No ghosts, no leaks:\
> **Total = Mapped + NA_struct + NA_fuse + NA_topo**.\
> A quiet ledger—where every absence has a name.

## Citation, license, and acknowledgments

Please cite Wu J. (2026), *SplitAligner: A Gene-Species Tree Reconciliation Framework Using Split-Based Branch Mapping*, [bioRxiv](https://doi.org/10.64898/2026.02.24.707838), and report the software version you used.

SplitAligner is released under the terms in [LICENSE](LICENSE).

I thank Chao Zhang (张超; [@chaoszhang](https://github.com/chaoszhang)) of the School of Life Sciences, Peking University, for his technical help and for sharing his `fastSplitAligner.py` implementation.
