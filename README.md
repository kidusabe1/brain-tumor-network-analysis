# Brain tumor network analysis

MATLAB analysis of structural and functional brain connectivity in controls and participants with glioma or meningioma across two visits. The pipeline computes graph metrics, structural rich-club curves, simulated lesion effects, structure–function coupling, and correlations with behavioral scores and tumor size.

## Setup

Use MATLAB with the Statistics and Machine Learning Toolbox and the Brain Connectivity Toolbox (BCT, 2019-03-03). The analysis uses the study's 68-region parcellation.

## Data and results

The repository includes the analysis inputs for 36 baseline and 27 follow-up scans, plus the full-run outputs under [results](results/). The [btc_data](btc_data/) folder contains the participant columns and connectivity data used by the scripts. The source dataset includes additional variables and time series.

Hannelore Aerts and Daniele Marinazzo, *Brain Tumor Connectomics*. This dataset was obtained from the OpenNeuro database. The source metadata lists PDDL v1.0. See the [preoperative dataset](https://doi.org/10.18112/openneuro.ds001226.v1.0.0), [postoperative dataset](https://doi.org/10.18112/openneuro.ds002080.v1.0.0), and [data descriptor](https://doi.org/10.1038/s41597-022-01806-4).

## Run

From the repository root in MATLAB, set BCT_ROOT to the directory containing rich_club_wu.m and run the main script.

```matlab
setenv('BCT_ROOT', '/path/to/2019_03_03_BCT')
network_analysis
```

The full run uses 100 random reference networks per scan and 1,000 model permutations. It creates numbered folders under results/ and replaces outputs with matching names on subsequent runs. Figures are in 06_Figures and summary tables in 07_Summary.

## Regenerate reports from local results

```matlab
Structural_Results_Summary             % Summary tables and figures
Structural_Results_Summary('pairedFC') % Paired FC modularity and hub figure only
fc_lesioning_report                   % FC lesioning tables and figure
```

## BrainNet Viewer

Run `brainnet_hub_visualization` from the repository root in MATLAB. It reads the saved FC hub classifications and the included [region coordinates](results/08_Intermediate_Data/coordinates.mat). Open `results/09_BrainNet/nodeROIs.node` in BrainNet Viewer. The accompanying CSV lists all 68 regional values.

For participants with both visits, the map shows the change in glioma hub prevalence minus the change in control hub prevalence. It uses the control group's mean coordinates. Column 4 gives the signed difference in change. Column 5 scales its absolute value by eight, with zero size below a 10 percentage point difference. This display cutoff has no statistical significance interpretation.
