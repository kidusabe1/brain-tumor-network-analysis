# Brain tumor network analysis

MATLAB analysis of structural and functional brain connectivity in controls and participants with glioma or meningioma across two visits. The pipeline computes graph metrics, structural rich-club curves, simulated lesion effects, structure–function coupling, and correlations with behavioral scores and tumor size.

## Setup

Use MATLAB with the Statistics and Machine Learning Toolbox and the Brain Connectivity Toolbox (BCT, 2019-03-03). The analysis uses the study's 68-region parcellation. Supply the study data locally in a sibling folder alongside the repository.

```text
parent/
├── brain-tumor-network-analysis/
│   ├── network_analysis.m
│   └── +networkHelpers/
└── btc_data/
    ├── preop/
    │   ├── participants.tsv
    │   └── sub-*/
    │       ├── FC.mat
    │       └── SC/
    │           ├── weights.txt
    │           └── centres.txt
    └── postop/  (same layout)
```

Each FC.mat must contain FC_cc_DK68. The participant tables must follow the study schema used in network_analysis.m. The script rescales structural weights by 75,000 to recover streamline counts.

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

Participant data and generated results are excluded from version control.
