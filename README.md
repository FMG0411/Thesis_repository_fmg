# Comprehensive Benchmarking of Pangenome Analysis Tools Using Galaxy

Link to the tool output data: <br>
https://doi.org/10.6084/m9.figshare.31440367


[TOC]: #
## Table of Contents
- [Motivation](#motivation)
- [Replication](#replication)
- [Results](#results)
- [Citing](#citing)


## Motivation

This thesis aims to benchmark commonly used pangenome analysis tools. Therefore three different datasets were used and all the tools were run on Galaxy with the same parameter settings as described by Nguyen, S.H. et al.  [https://doi.org/10.1186/s13059-024-03362-z]. Panqc, an adapted version of roary_plots.py and python jupyter notebook scripts were used for the benchmarking and analysis.

## Replication

To replicate this benchmark, the scripts and the tool outputs can be found inside this repository, as well as a link to the large input datasets that were used to run the tools on Galaxy. These are available on Figshare at DOI https://doi.org/10.6084/m9.figshare.31440367.

The links to the Galaxy histories: <br>

- https://usegalaxy.eu/u/fmg/h/roary-with-all-datasets
- https://usegalaxy.eu/u/fmg/h/panta-with-all-datasets
- https://usegalaxy.eu/u/fmg/h/panaroo-with-all-datasets
- https://usegalaxy.eu/u/fmg/h/ppanggolin-with-all-datasets
- https://usegalaxy.eu/u/fmg/h/pirate-with-all-datasets

NOTE: The directory structure must be maintained for the scripts to function correctly. The repository is usually organized by bacterial species base folders, with tool specific subfolders containing the required files for each analysis.

```
gene_p_a_csv:
    ├── Species_A/
    │   ├── Tool_1/
    │   └── Tool_2/
    │   └── Tool_3/
    └── Species_B/
    │   ├── Tool_1/
    │   └── Tool_2/
    │   └── Tool_3/
```

## Results

The resulting analysis scripts and plots can be found inside this repository. <br>


## Citing

PanTA: <br>
https://link.springer.com/article/10.1186/s13059-024-03362-z#availability-of-data-and-materials <br>

Panaroo: <br>
https://link.springer.com/article/10.1186/s13059-020-02090-4 <br>

Roary: <br>
https://academic.oup.com/bioinformatics/article/31/22/3691/240757 <br>
 
PPanGGOLiN: <br>
https://pmc.ncbi.nlm.nih.gov/articles/PMC7108747/ <br>

Pirate: <br>
https://academic.oup.com/gigascience/article/8/10/giz119/5584409 <br>

Panqc: <br>
https://doi.org/10.1093/bioinformatics/btaf219 <br>

