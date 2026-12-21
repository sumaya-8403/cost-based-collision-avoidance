# Cost-Based Alarm Thresholds for Satellite Collision Avoidance

Code and data for the paper **"Choosing When to Manoeuvre: Cost-Based Alarm Thresholds for Satellite Collision Avoidance on ESA Conjunction Data"** by Sumayathul Haire Shahul Hameed (Monash University Malaysia).

Satellite operators decide about two days before closest approach whether to manoeuvre. This project treats that choice as a cost-sensitive decision: a missed high-risk event costs *R* false alarms, with *R* derived from published operator thresholds, and the alarm threshold is chosen to minimise expected cost. On ESA's public conjunction data, the tuned threshold lowered expected cost by 27% relative to the conventional threshold of 10⁻⁶ across 20 repeated splits, and by 45% on 2018–2019 events when chosen on 2015–2017 events.

## Repository contents

| File | Contents |
|---|---|
| `analysis.R` | The full analysis, from data cleaning to every table and figure in the paper |
| `SW-All.txt` | CelesTrak daily space-weather record, used to recover event dates |
| `results/knitted_output.html` | The knitted record of the run that produced the paper's numbers, with all code and output |
| `paper/` | The paper (PDF) and its LaTeX source |

## Data

The analysis uses the training file of ESA's Collision Avoidance Challenge:

> Uriot, T., Izzo, D., Martinez-Heras, J., Letizia, F., Siminski, J., & Merz, K. (2021). *Collision Avoidance Challenge Dataset*. Zenodo. https://doi.org/10.5281/zenodo.4463683

The dataset is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). A copy of `train_data.csv` is redistributed here, unchanged, as the `train_data.zip` asset of this repository's [Releases](../../releases) page, because the file is larger than GitHub allows in a repository. Download it from either source and place `train_data.csv` (or `train_data.zip`) in the repository folder.

The space-weather record is from CelesTrak (Kelso, T. S., *Space Weather Data: SW-All*, https://celestrak.org/SpaceData/SW-All.txt) and is included for reproducibility.

## Running the analysis

Requirements: R with the packages `tidyverse`, `rpart` and `GGally`.

```r
install.packages(c("tidyverse", "rpart", "GGally"))
```

Then, from the repository folder:

```bash
Rscript analysis.R
```

Random seeds are fixed (`set.seed(5145)` and `set.seed(123)`), so the results should match `results/knitted_output.html`.

## Citation

If you use this code, please cite the paper (see `CITATION.cff`) and the dataset above.

## Licence

The code is released under the MIT licence (see `LICENSE`). The dataset and the space-weather record remain under their original terms.
