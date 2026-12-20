# [CNet-Cox for interpretable network biomarker discovery and survival risk scoring in precise breast cancer prognosis](https://github.com/zpliulab/CNet-Cox)

<!-- CNet-Cox: Network prognostic biomarkers identification by Cox proportional hazards model with connectivity network-regularized constraints -->

![Screenshot](Figure/Framwork_Github.png)

## CNet-Cox

<!--START_SECTION:news-->

* A **C**onnected **Net**work-regularized **Cox** roportional hazards model (**CNet-Cox**) is proposed to perform **feature selection**.
* In real-world **breast cancer (BRCA) dataset**, we validated the CNet-Cox model is efficient to identify the **connected-network-structured features** that can serve as **prognostic biomarkers**.
* In the comparison study, we also proved the proposed **CNet-Cox** results in better classification performance and feature interpretability than other seven method named **ENet-Cox**, **Lasso-Cox**, **L0-Cox**, **L1/2-Cox**, **SCAD-Cox**, **MCP-Cox** and **Ridge-Cox**.
* For new projects, we recommend our new **Python package [CNet](https://github.com/LingyuLi-math/CNet)**, a unified and easy-to-use framework that includes **CNet-Cox**.
* If you have any questions about **CNet-Cox**, please directly contact the corresponding author [Prof. Zhi-Ping Liu](https://scholar.google.com/citations?user=zkBXb_kAAAAJ&hl=zh-CN&oi=ao) with the E-mail: zpliu AT sdu.edu.cn

<!--END_SECTION:news-->

## Citation

Lingyu Li, Weiqin Zhao, Qingpeng Zhang, Wai-Ki Ching and Zhi-Ping Liu. "**CNet-Cox for interpretable network biomarker discovery and survival risk scoring in precise breast cancer prognosis**." [npj Digital Medicine, 2026](https://www.nature.com/articles/s41746-026-02756-6).

## R packages

* [glmSparseNet](https://bioconductor.org/packages/release/bioc/html/glmSparseNet.html) (v1.8.1).
* [curatedTCGAData](https://www.bioconductor.org/packages/release/data/experiment/html/curatedTCGAData.html) (v1.12.1).
* [TCGAutils](https://bioconductor.org/packages/release/bioc/html/TCGAutils.html) (v1.10.1).
* [dplyr](https://cran.r-project.org/web/packages/dtplyr/index.html) (v1.0.8).
* [DESeq2](https://bioconductor.org/packages/release/bioc/html/DESeq2.html) (v1.30.1).
* [igraph](https://cran.r-project.org/web/packages/igraph/index.html) (v2.1.4).
* [caret](https://cran.r-project.org/web/packages/caret/index.html) (v7.0-1).
* [dplyr](https://cran.r-project.org/web/packages/dtplyr/index.html) (v1.3.1).
* [tidyverse](https://cran.r-project.org/web/packages/tidyverse/index.html) (v2.0.0).
* [rlang](https://cran.r-project.org/web/packages/rlang/index.html) (v1.1.6).
* [survival](https://cran.r-project.org/web/packages/survival/index.html) (v3.8.3).
* [glmSparseNet](https://bioconductor.org/packages/release/bioc/html/glmSparseNet.html) (v1.8.6).
* [survminer](https://cran.r-project.org/web/packages/survminer/index.html) (v0.5.0).
* [litedown](https://cran.r-project.org/web/packages/litedown/index.html) (v0.7).

## Data

<!--START_SECTION:news-->

* **Code** provides all **R/Matlab/Python** scripts required to reproduce and utilize **CNet-Cox**.
* **Data** gives necessary input/output files by the **R/Matlab/Python** codes. *Note: Some input files only give the first few lines due to upload size limitation, but this does not affect the results of **CNet-Cox**.* Especially, *Independent_data* and *Feature_data* are two files (original expression and PRS gene expression) from independent GEO datasets (See ``feature_select_GEO.R``).
* **Supp** presents additional supporting files that contained in **CNet-Cox**.
* **Validation** provides the original supporting files (high-resolution images) used for validating the PRS genes induced by **CNet-Cox** for breast cancer.

<!--END_SECTION:news-->

## R codes for Data

The **number (1), (2), ...** represents the order in which the Sript runs in CNet-Cox.

<!--START_SECTION:news-->

* (1) ``TCGA_pro_clin_DE.R``  --  Download gene expression datat of BRCA samples with clinical information, select  928 "surviving" + 152 "deceased" samples to get 196 DEGs and make Volcano plot (Fig. 2A), and integrate DEGs with prior knowledges, select component and node-cut set.
* (2) ``Data_split.R``  --  According to the random seeds of other methods, the scaled data of the union gene of TCGA is divided into training data and testing data.
* (3) ``TCGA_pro_clin_Cox_544_rep5.R``  --  Run compared methods (ENet-Cox, L0-Cox, L1/2-Cox, Lasso-Cox, MCP-Cox, SCAD-Cox), with **input** 'TCGA_BRCA_clin_546_1080.txt'.

```bash
library(curatedTCGAData)
brca <- curatedTCGAData(diseaseCode = "BRCA", assays = "RNASeq2GeneNorm", version = "1.1.38", dry.run = FALSE)
```

<!--END_SECTION:news-->

## R codes for Result

The **number (0), (1), ...** represents the order in which the program runs in our work.

<!--START_SECTION:news-->

* (0) ``MyFunctions.R`` and ``myoverlap_separate2GroupsCox.R`` -- The core function used in the subsequent analysis scripts.
* (1) ``CI_repeat.R`` -- Feature network of CNet-Cox (Fig. 2B); Survival analysis of 68 prognostic  markers (Fig. 2G); Univariate and multivariate Cox analysis (Tab. S4) **[Updated]**; Anthracycline-sensitive validation (Fig. 3F,G); Internal validation using six-gene PRS (Fig. 4B); Overlap of oncotype21 and mamamprint70 (Fig. 6G-H).
* (2) ``feature_select_GEO.R`` -- Select expression of six genes in PRS (with time and clinical information; [8*159]) from external GEO datasets. **Input**: Data/Independent_data. **Output**: Data/Feature_data/Data_GEO.
* (3) ``feature_survival_external_index.R`` -- Calculate PRS values based on PRS in Eq. (1) on external GEO datasets (from *feature_select_GEO.R*).
* (4) ``GSE96058_expr.R``  --  [For revision] External validation using new breast cancer subtype dataset, CNet-Cox gets good prognostic risk prediction using PRS index for ER+ and TNBC patients.
* (5) ``CNet_robust_revision.R`` -- [For revision] Demonstrate the robustness of CNet-Cox. This script calculates the C-index of CNet-Cox across four independent 10-fold cross-validations (results are available in *CNetCoxComResults.xlsx*) and visualizes the overlap among selected features in these runs (Fig. S2).
* (6) ``GSE20711_expr.R`` -- Pro-process the GEO dataset (*GSE20711_series_matrix.txt*) and extract clinical information (*GSE20711_scale_outcome_os.txt*)
* (7) ``feature_select_GSE20711.R`` -- Extracts six gene expression values from the preprocessed GEO dataset, calculates the PRS score, and plots a boxplot comparing PRS scores between tumor and normal samples (followed by ``GSE20711_expr.R``). [Also fit for ``feature_select_GSE42568.R``. Could omitted, don't used in this work.]
* (8) ``TCGA_pro_clin_nomogram.R`` -- Used to count the clinical information of TCGA (Fig. 4C-D).
* (9) ``Box_sim.R`` -- isualize the Metascope results of the functional enrichment analysis from *CNet/all.tk57fofgx/Enrichment_GO* (Fig. 3A,B).
* (10) ``Box_sim_cluster.R`` -- Plot SS-measure figure according to function enrichment analysis (Fig. 3C,D,E).
* (11) ``Bar_BoublePlot.R`` -- Plots the double y-axis figure comparing feature selection methods based on C-index and number of selected features (Fig. 2F).

<!--END_SECTION:news-->

## Matlab codes

<!--START_SECTION:news-->

**Note**: If you encounter the error **Unrecognized function or variable 'cvx_begin'.**, it means the ``cvx`` package has not been installed.

<!-- [UPDATED] START: log_sum_exp -->

> **Where is ``log_sum_exp``?** ``log_sum_exp`` (used in ``LogitisLapCox.m`` and ``LogitisLapCoxexample.m``) is **not** defined in this repository. It is a built-in function of the third-party **CVX** toolbox and becomes available once CVX is installed as described below. To check, run ``which log_sum_exp`` in MATLAB: it should point to a file inside your ``cvx`` folder. If MATLAB reports **Unrecognized function or variable 'log_sum_exp'.**, CVX has not been installed or is not on the MATLAB path.

<!-- [UPDATED] END -->

<!-- [UPDATED] START: bundled cvx package -->

> For convenience, the ``cvx`` package for MATLAB on macOS (Intel, 64-bit) is now included in this repository as ``Code/cvx-maci64.zip``. Users on Linux or Windows still need to download the matching bundle from the CVX website (Option B).
>
> ```
> Code
> ├── cvx-maci64.zip   # cvx package for MATLAB on macOS
> ├── Matlab
> ├── Python
> └── R
> ```

- **Option A - Use the bundled package (macOS).** Unzip ``Code/cvx-maci64.zip`` and move the resulting ``cvx`` folder into the ``toolbox`` folder of your MATLAB installation (or any directory you prefer), for example:

```bash
cd CNet-Cox/Code
unzip cvx-maci64.zip
mv cvx /Applications/MATLAB_R2020a.app/toolbox/   # replace with your own MATLAB path
```

<!-- [UPDATED] END -->

- **Option B - Download from the website.** Download the ``cvx`` package from the [CVX Home Page](http://cvxr.com/cvx/download/), where *Standard bundles* for Linux, Mac and Windows can be chosen. Then unzip the downloaded file to your chosen directory (e.g., D:\Applications\MATLAB\R2020a\toolbox).
- **Install in MATLAB (both options).** In the **Command Window** of MATLAB, go to your ``cvx`` folder and run ``cvx_setup``:

```matlab
cd 'D:\Applications\MATLAB\R2020a\toolbox\cvx'        % Windows example
% cd '/Applications/MATLAB_R2020a.app/toolbox/cvx'    % [Updated] macOS example
cvx_setup
```

<!-- [UPDATED] START: server / no write permission -->

- **On a server or without admin rights.** If you cannot write to the MATLAB installation folder (e.g., on a shared server), put the ``cvx`` folder in your home directory (e.g., ``~/cvx``) and run ``cvx_setup`` from there. To keep ``cvx`` available in later MATLAB sessions, run ``savepath`` after ``cvx_setup``. If ``savepath`` is not permitted, add ``addpath(genpath('~/cvx'))`` to your ``startup.m``.

<!-- [UPDATED] END -->

To evaluate CNet-Cox on *Data_train* and *Data_test*, simply run the provided script:

```bash
cd CNet-Cox/Code/Matlab
matlab  # activate matlab R2020a or R2020b
matlab -r Coxmain.m
```

* (1) ``Coxmain.m`` -- main function.
* (2) ``costFunctionCox.m`` -- Objective function. **[Updated]** Debugged to follow Eq. (13) of the paper.
* (3) ``cvCox.m`` -- Cross validation to select optimal parameters. **[Updated]** Debugged.
* (4) ``cvCoxexample.m`` -- Cross validation to select optimal parameters - an example.
* (5) ``Laplcian_Matrix.m`` -- Laplacian matrix according to the adjacency matrix.
* (6) ``LogitisLapCox.m`` -- LogitisLap function for CV. **[Updated]** Debugged.
* (7) ``LogitisLapCoxexample.m`` -- LogitisLap function for CV - an example.
* (8) ``SGNLR.m`` -- SGNLR function for LogitisLap.
* (9) ``getLambMaxCox.m`` -- getLambMax function for cv.
* (10) ``PredictSVM.m`` -- Predict function on test dataset.
* (11) ``plotROC.m`` -- Roc curve function on test dataset.
* (12) ``confusion.m`` -- Confusion matrix.
* (13) ``printConMat.m`` -- Output confusion matrix.
* (14) ``RiskMatrix.m`` -- Risk mmatrix constuction.
* (15) ``RiskMatrixexample.m`` -- Risk mmatrix constuction - an example.

<!--END_SECTION:news-->

## Python codes

<!--START_SECTION:news-->

* (1) ``Fig1A_Radar_figure.ipynb`` -- Plot the radar figure.
* (2) ``Fig2_pvalue_simulation.ipynb`` -- Plot two differential gene with p values and simulation.
* (3) ``Spatial_validation_externaldata.ipynb`` -- Validate PRS gene on spatial dataset and compare PRS score with MammaPrint and OncotypeDX.

<!--END_SECTION:news-->

## Acknowledgements

We sincerely thank **Buchan Liang** (Data Science, University of California, Davis) for carefully reviewing our code and pointing out some issues, which helped us debug CNet-Cox. We debugged four scripts. The model is unchanged.

* ``Code/Matlab/costFunctionCox.m`` -- the Cox partial likelihood now follows Eq. (13) of the paper.
* ``Code/Matlab/LogitisLapCox.m`` and ``Code/Matlab/cvCox.m`` -- the same fix for cross-validation; the cross-validation score now follows Eq. (14), and the risk sets use the survival time.
* ``Code/R/CI_repeat.R`` (line 317) -- the event is now coded as ``status==1`` (1 = death, 0 = censored).

**Note**: The files in *Data/Result* and the ``lambda_opt`` values in ``Coxmain*.m`` are those of the published analysis, obtained before this debug.

### Run the debugged code

Prepare running folder

```bash
cd CNet-Cox
export RUN="$(cd .. && pwd)/CNetCox_run"
mkdir -p "$RUN/CNetCox"
cp -r Code/R Code/Matlab Data "$RUN/CNetCox/"
mkdir -p "$RUN/CNetCox/Data/TCGA_NEW"   
```

**Debugged code.** Refit CNet-Cox with the reselected lambda (22.279; a few minutes), then run the same R script with the corrected event coding. The second ``sed`` expression sets the relative cut-off to 5.12e-4, i.e. an absolute coefficient above 1e-4.

```bash
cd "$RUN/CNetCox/Matlab"
sed -e "s#^path = .*#path = '$RUN/CNetCox/Data/';#" -e "s/^lambda_opt = .*/lambda_opt = 22.279/" Coxmain3.m > Coxmain3_debug.m
matlab -batch "Coxmain3_debug"

cd "$RUN/CNetCox/R"
sed -e "s#^path <- .*#path <- '$RUN/'#" -e "s/markerselect(3,5.15e-2)/markerselect(3,5.12e-4)/" -e "s/^# write.csv(marker3/write.csv(marker3/" -e "s/^# write.table(genedata2/write.table(genedata2/" CI_repeat.R | head -n 374 > CI_debug.R
echo "print(length(marker3)); print(mul_coef)" >> CI_debug.R
Rscript CI_debug.R
```

Expected: 68 connected genes (14 shared with the old version), C-index 0.933.
