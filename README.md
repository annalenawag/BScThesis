# BScThesis: Prior Sensitivity of SBM CLustering in a PTSD symptom network 

Code for my Bsc thesis in Psychology at the University of Amsterdam

- **Author:** Anna Lena Wagner
- **Supervisor:** Nikola Sekulovski
- **Status:** developed on decoy data (analysis blinding).

## About

How PTSD symptoms cluster can be estimated with a Bayesian network model that uses a stochastic block model (SBM) prior. This requires choosing priors. This project examines to what extent conclusions about PTSD symptom clusters depend on prior choices. The data of Hoorelbeke et al. (2021) is reanalysed for this purpose.

The analysis has three parts:

1. **Prior sensitivity analysis (main):** how sensitive are the number of clusters and
   the symptom allocations to the priors on the number of blocks (λ) and the
   concentration of cluster sizes (ε)?
2. **Blocks vs clusters (exploratory):** do λ and ε affect the number of blocks
   differently from the number of clusters (occupied blocks)?
3. **Beta check:** at the main setting, do the results change when the Beta priors on
   within- and between-cluster edge inclusion are varied?

| Term | Meaning |
|---|---|
| **Block** (K) | A possible group in the model. Blocks can be empty |
| **Cluster** (T) | A block that contains at least one symptom |
| **λ** | Prior on the number of blocks (expected number = λ + 1) |
| **ε** | Prior on how symptoms are spread over the blocks (lower = more unequal sizes and more empty blocks) |
| **Beta priors** | Priors on how likely edges are within and between clusters |


## Data

17 PTSD symptoms (PCL-C) of 291 healthcare workers from Hoorelbeke et al. (2021).

## Files

| File or folder | Content |
|---|---|
| `BSc_analysis.R` | Main script: runs the full analysis |
| `T_functions.R` | Functions for the number of clusters, provided by thesis supervisor |
| `data/` | Data (not included) |
| `fits/`, `fits_real/` | Saved models for the decoy and real data (not included, created by the script) |
| `output/` | tables (.csv) and session info |
| `figures/` | figures (.pdf) |

## How to run

**Requirements:** R 4.6.2 with bgms 0.2.0.0, easybgm 0.5.1, mclust 6.1.4, ggplot2 4.0.4 and pheatmap 1.0.13. All versions are listed in `output/session_info.txt`.

1. Download this repository and set its folder as the working directory in R.
2. Place the data file in `data/` and `T_functions`in the working directory.
3. In section 0.2 of teh script set:
   - `use_data`: `"decoy"` or `"real"`
   - `run_fits`: `TRUE` to fit all models (needed the first time), `FALSE` to use saved models
4. Run the script from the top.

Fitting all 11 models takes about ___ minutes.

Decoy and real runs save their models to different folders, but their tables and figures to the same `output/` and `figures/` folders.

## Analysis

| | Settings |
|---|---|
| **Grid** (9 models) | λ = 1, 2, 3, 4 combined with ε = 0.33, 1, 3 |
| **Main setting** | λ = 2, ε = 1 (part of the grid) |
| **Beta check** (2 models) | At the main setting: Uniform Beta(1, 1) within and between, and Strong Beta(8, 1) within and Beta(1, 8) between |
| **Edge priors** (all other models) | Weak: Beta(3, 1) within blocks, Beta(1, 3) between blocks |
| **Interaction prior** (all models) | Normal, scale = 1 |
| **Sampling** (all models) | 4 chains, 25,000 iterations and 5,000 warm-up iterations per chain, seed 208 |

## Results


## Results

Files in `output/`:

| File | Content |
|---|---|
| `descriptives.csv` | Mean, SD nb of missing values, nb of responses per answer category
| `convergence.csv` | Prior settings and Largest R-hat per model
| `Main_summary.csv` | Main setting: most likely number of clusters, its probability, probability of three clusters, Bayes factor and ARI with Hoorelbeke et al. (2021) |
| `Main_allocations.csv` | Main setting: cluster allocation of each symptom, next to Hoorelbeke et al. (2021) |
| `PriorSens_summary.csv` | Means, modes, Bayes factors and adjusted Rand index (ARI) per model |
| `PriorSens_PosteriorDist.csv` | Prior and posterior probability distribution for blocks and clusters |
| `PriorSens_range.csv` | Lowest and highest posterior mean and mode across the 9 grid models |
| `PriorSens_allocations.csv` | Symptoms cluster allocation per model |
| `PriorSens_coclustering.rds` | Co-clustering matrices of all models |
| `BetaCheck_summary.csv` | Mean and mode of the number of clusters, probability of three clusters, Bayes factors and ARI with the Weak prior per Beta setting |
| `BetaCheck_allocations.csv` | Symptoms cluster allocation per Beta setting |
| `session_info.txt` | R and package versions

Files in `figures/`:

| Figure | Content |
|---|---|
| 1 | Co-clustering probabilities at the main setting |
| 2 | Edge evidence at the main setting (BF threshold 10) |
| 3 | Network at the main setting |
| 4 | Posterior mean number of clusters |
| 5 | Distributions (prior and posterior) of the number of clusters |
| 6 | Cluster allocations of individual symptoms |
| 7 | Co-clustering probabilities of the 9 grid models |
| 8 | Posterior mean number of blocks vs clusters |
| 9 | Mean number of empty blocks (blocks minus clusters) |
| B1 | Distributions of the number of blocks and clusters per Beta setting |
| B2 | Cluster allocations of individual symptoms per Beta setting |
| B3 | Co-clustering probabilities per Beta setting |
| A1 | Convergence (largest R-hat per model) |
| A2 | Posterior mode (number of clusters) |
| A3a | Bayes factors (more than one vs one, 3 vs 4) for blocks and clusters |
| A3b | Bayes factors (more than one vs one) for blocks and clusters as a heatmap |
| A4 | ARI between the grid models |
| A5 | ARI with Hoorelbeke et al. (2021) |
| A6 | Distributions (prior and posterior) of the number of blocks vs clusters |

## References

- Hoekstra, R. H. A., Huth, K. B. S., Sekulovski, N., Delhalle, M., & Sarafoglou, A. (2026).
Analysis blinding as a complement to preregistration: A tutorial for network analysis.
*Advances in Methods and Practices in Psychological Science, 9*(4).
https://doi.org/10.1177/25152459261481079
- Hoorelbeke, K., Sun, X., Koster, E. H., & Dai, Q. (2021). Connecting the dots: A network approach to post‐traumatic stress symptoms in Chinese healthcare workers during the peak of the Coronavirus Disease 2019 outbreak. *Stress and Health*, 37(4), 692-705. https://doi.org/10.1002/smi.3027
- Sekulovski, N., Arena, G., Haslbeck, J., Huth, K., Friel, N., & Marsman, M. (2026). A stochastic block prior for clustering in graphical models. *Psychological Methods*. Advance online publication. https://doi.org/10.1037/met0000847

## Contact

anna.lena.wagner@student.uva.nl
