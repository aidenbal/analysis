# Localized White-matter Tractography and Structural Integrity Correlations with Physiological/ Psychological Stress


## Research question

Do white-matter bundles have associations with various dimensions of stress?
Can tractography reveal insights into localized clusters that are most important?
How can machine learning be used to predict these outcomes?

## Data

Leipzig Study for Mind-Body-Emotion Interactions

| Outcome | Type |
|---|---|
| PSQ (Perceived Stress Questionnaire, overall score) | Self-reported perceived stress |
| TICS (Trier Inventory for Chronic Stress, screening scale) | Self-reported chronic stress |
| MAP (mean arterial pressure) | Physiological, stress-related proxy) |

MAP = diastolic + (systolic − diastolic) / 3

## Analyses

The first data analyses were a whole brain exploratory model which averaged FA along every bundle generated and examined their relationship with the stress outcomes. This whole brain screening allowed for a general white-matter overview in relation to stress using the tracts successfully generated. In the second analyses, pyAFQ obtained FA at 100 nodes along each bundle for increased anatomic specificity and localization. Rather white-matter pathway averages, these analyses compared the selected bundles to the stress outcomes along divided portions of the pathway. This allows for segmentation as to where along the bundle has regions or clusters with higher associations

Machine learning using elastic net modeling was a key component of this analysis. The selected regions of interest and their node base tractography outputs for FA were utilized to understand if a model could predict one's outcome variable. In order to prevent overfitting and evaluate the robustness of the model, cross validation using 10 fold training was implemented. Elastic net was chosen because this automatically chose the most important predictors. In this case, these predictors are the regions of interest. Additionally, the use of elastic net modeling was justified to see if the outcome variable can be predicted by the regions of interest. 






## Repository structure

```
analysis_code.R   Full analysis: data merge, node-wise regressions, ROI clusters,
                  nested-CV Elastic Net, baseline comparison, regression, figures
results/          Summary tables (CSV)
figures/          Figures (PNG)
```



## Author

Aiden Balandan
