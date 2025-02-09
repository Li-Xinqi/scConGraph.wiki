# scConGraph
scConGraph is a scalable cross-time Context Graph model for reconstructing tumor cell dynamic responses from paired perturbation or time-seiries single-cell transcriptomics. 

**Input**: Paired scRNA-seq samples with condition labels.

**Output**: Cell clusters within each condition and their alignment across conditions (“flows”).

<p align="left">
  <img width="800"  src="images/flowchart.jpg">
</p>

In this tutorial, we will show the `scConGraph` framework using two scRNA-seq samples from paired control and gemcitabine-treated PDXs derived from a PDAC patient (P1 in the article). 

It is recommended to run this tutorial in Jupyter Notebook for better visualization and interactive exploration.


## 0. Prepare

The **input data** for `scConGraph` is a **combined Scanpy object** (`AnnData`) that includes paired scRNA-seq samples from two different conditions or time points, with labels indicating their respective conditions. 

* Before using `scConGraph`, the dataset is expected to be preprocessed, including cell and gene quality control. For preprocessing steps, please refer to the [Scanpy tutorial](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html). 

* The cell annotation information stored in `adata.obs` should contain a column specifying the **condition** of each cell. 

As an example, we consider a merged dataset containing control ("Ctrl") and gemcitabine-treated ("Gemc") samples from P1. The data structure is as follows:  

``` Python
import scanpy as sc
from collections import Counter
# read the combined scanpy object
dataPath = "./P1/"
adata = sc.read(dataPath + 'P1_preprocessed.h5ad')
print(adata)
# Output:
# AnnData object with n_obs × n_vars = 13919 × 16722
#     obs: 'conditions', 'patient', 'nCount_RNA', 'nFeature_RNA', 'percent_diss', 'percent_mito', 'percent_ribo'
```

Check the conditions:
```Python
print(Counter(adata.obs['conditions']))
# Output:
# Counter({'Ctrl': 8086, 'Gemc': 5833})
```

## 1. Create an scConGraph object
### 1.1 Initialize the Environment  
Firstly, we define the following key parameters required for the `scConGraph` analysis: 
* `run_label`: The dataset name. 
* `condition_col`: The column name in `adata.obs` that specifies the experimental conditions. 
* `ctrl_name`: The label in `adata.obs[condition_col]` that represents the **control condition** (or the first time point in a time-series dataset).  
* `treat_name`: The label in `adata.obs[condition_col]` that represents the **treated condition** (or the subsequent time point).  
* `resultPath`: The directory path where analysis results will be saved.  
* `LINE_Path`: The path to the LINE toolkit (LINUX version), implemented in C++, which can be installed from [LINE](https://github.com/tangjianpku/LINE/tree/master/linux). 

``` Python
import scConGraph as scg
import os
import scanpy as sc
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import copy

# Define parameters
runLabel = "P1"   
condition_col = 'conditions'
ctrl_name= 'Ctrl' # control
treat_name = 'Gemc' # gemcitabine-treated
resultPath = "./results/" + runLabel + "/"
LINE_Path = './LINE/linux/line'

# Create the results directory if it does not exist
if not os.path.exists(resultPath):
    os.makedirs(resultPath)
```
**Note:** 
If you prefer not to install `scConGraph` by pypi， you can alternatively download the script directly from the GitHub repository: [scConGraph/scConGraph.py](https://github.com/Li-Xinqi/scConGraph/blob/main/scConGraph/scConGraph.py).

Then, manually import the module as follows:
```Python
import sys
sys.path.append('/github/scConGraph-main/scConGraph/')
import scConGraph as scg
```
### 1.2  Create an scConGraph object
Next, we initialize an `scConGraph` object (`scg_obj`) using the `createScConGraphObj` function:
``` Python
# If normalization has not been performed, apply the following preprocessing steps:
sc.pp.normalize_total(adata) # Normalize total counts 
sc.pp.log1p(adata) # Logarithmize the data

# Create the scConGraph object
scg_obj = scg.createScConGraphObj(
    sc_obj_comb = adata, 
    key = condition_col, 
    ctrl_name = ctrl_name, 
    treat_name = treat_name, 
    runLabel = runLabel, 
    resultPath = resultPath
)
```
**scConGraph Object Structure**: The `scg_obj` contains the following attributes:
* Scanpy objects
  * `scg_obj.data_comb`: Combined scRNA-seq dataset across conditions.
  * `scg_obj.data_ctrl`, `scg_obj.data_treat`: Control and treated datasets, used for clustering and UMAP visualization.

* Input basic information
  * `scg_obj.key`: Condition column name, used to split `scg_obj.data_comb` into `scg_obj.data_ctrl` and `scg_obj.data_treat`.
  * `scg_obj.ctrl_name`, `scg_obj.treat_name`: Labels for control and treated conditions.
  * `scg_obj.runLabel`: Dataset label.
  * `scg_obj.resultPath`: Directory path for storing results.
*  Alignment Matrices
    * `scg_obj.transition_TPM`, `scg_obj.origin_TPM`: Transition probability matrices, storing alignment results.
* Visualization Settings
  * `scg_obj.ctrl_colors`, `scg_obj.treat_colors`: Default color lists for control and treated clusters (can be customized by the user).



### 1.3 Preprocessing  

We perform the single-cell preprocessing pipeline, including highly variable gene selection, regressing out unwanted sources of variation, data scaling and Principal Component Analysis (PCA), applied to the combined, control, and treated subsets to ensure proper processing before further analysis (see the [Scanpy tutorial](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html) for details).

```python
scg_obj.preProcess()
```
### 1.4 Optional: Preparation for Evaluation

We can perform Leiden clustering and UMAP visualization on all three subobjects to obtain clustering and visualization results under both the **single-sample** and **combined-sample** strategies. These results will later be used to compare `scConGraph` in the Section [6. Evaluation](#6-optional-evaluation-of-information-integration-ability).  
- Single-sample strategy: Performing dimensionality reduction and clustering separately for each condition, which **captures cell heterogeneity within a single condition**. 
- Combined-sample strategy: Performing dimensionality reduction and clustering on the combined dataset from both conditions, which **captures shared features across conditions**.

``` Python
# Optional
# Initially set clustering resolutions (these values can be adjusted later)
res_comb = 0.3
res_ctrl = 0.35
res_treat = 0.5

# Run clustering with the specified resolution values
scg_obj.runClustering(resolution_comb = res_comb, resolution_ctrl = res_ctrl, resolution_treat = res_treat)

# Save a copy of the object to facilitate later adjustments of the resolution parameter 
# for comparison with the clustering results from scConGraph
scg_obj_copy = copy.deepcopy(scg_obj)
```
The following clustering results and their corresponding UMAP visualizations are displayed under both the single-sample and combined-sample strategies:

``` Python
scg_obj.showUMAP( UMAP = 'single_UMAP', Cluster = 'leiden_single')
scg_obj.showUMAP( UMAP = 'comb_UMAP', Cluster = 'leiden_comb')
```
<p align="left">
  <img width="500"  src="images/Single.png">
</p>
<p align="left">
  <img width="500"  src="images/Comb.png">
</p>


## 2. Construct a control-treatment bi-layer graph by cells' expression similarities

In the **control-treatment bi-layer graph**, **nodes** represent single cells under different conditions, while **edges** encode expression similarities either within the same condition (given-time edges) or across different conditions (cross-time edges).  

### 2.1 Edge Weight Calculation  
The edge weights are computed using an **α-decaying generalized Gaussian kernel**, which quantifies local affinities between cells:  
<p align="center">
  <img width="400"  src="images/formula1.png">
</p>

where:  
- `x` and `y` represent the 50-dimensional principal components of the cells.  
- `ε_k(x)` denotes the Euclidean distance from `x` to its respective `k`-th nearest neighbor. 
- `α` controls the decay rate of the kernel.  
- The 1/2 factor ensures symmetric local affinity.  

The **given-time edge** weights, which connect cells within the same condition, are computed based on the feature space spanned by the heterogeneous cells in that condition (using PCA in `scg_obj.data_ctrl.obsm['X_pca']` or `scg_obj.data_treat.obsm['X_pca']`). 

The **cross-time edge** weights, which link cells across different conditions, are derived from their shared feature space (using PCA in `scg_obj.data_comb.obsm['X_pca']`).  

``` Python
# Default parameters: alpha = [20, 50], k = 3
edge_weight_comb = scg_obj.calculateAffinity()
``` 
**Output Files:**

The function generates five `.txt` files stored in `resultPath`:

**(1) Affinity matrices files**

`P1_Comb_similarity_alpha20_raw.txt`  
`P1_Comb_similarity_alpha50_raw.txt`

These files store cell-cell affinity matrices between control and treated cells, computed with different `α` values (`alpha = [20, 50]`):  
- Denser graph (`α=20`): used for learning cell embeddings, ensuring computational efficiency while accurately positioning cells.  
- Sparser graph (`α=50`): used for cell alignment, ensuring that each control cell aligns with only a few treated cells and vice versa.  

**(2) Edge weight files**

`P1_Comb_edge_weight_alpha20_raw.txt` (cross-condition edges)  
`P1_Ctrl_edge_weight_alpha20_raw.txt` (within-control edges)  
`P1_Treat_edge_weight_alpha20_raw.txt` (within-treated edges)  

Each row representing an edge in the file follows the format: `Node 1, Node 2, Edge Weight`

### 2.2 Optional: Parameter Selection
The default parameters (`alpha` and `k`) in `scg_obj.calculateAffinity()` have been tested on multiple datasets and confirmed to be effective. To assist users in further fine-tuning parameters for their own datasets, we provide an explanation of parameter effects and a function to visualize node degree distributions under different values of `alpha` and `k`.  

**(1) Effect of parameters** 

- `α`: Controls the **rate of weight decay**.  
- `ε`: Controls the **size of the local neighborhood**.  

Smaller `α` and larger `ε` incorporate more global information, while larger `α` and smaller `ε` sharpen local neighborhood relationships, preventing over-smoothing and better capturing heterogeneity. To adaptively construct graph edges while avoiding extremely high or low node degrees, we introduce an adaptive neighborhood size `ε_k`, which replaces `ε` and uses the distance to the k-th nearest neighbor. A larger `k` yields a larger `ε_k`.

<p align="left">
  <img width="400"  src="images/parameter_selection.png">
</p>

**(2) Visualizing node degree distributions under different parameters**

``` Python
scg_obj.plot_degree_distributions(
    object_type='Ctrl', # Options: 'Ctrl', 'Treat', 'Comb'
    alpha_list = [5, 10, 20, 30, 50], 
    k_list = [2, 3, 5, 100],
    threshold=1e-40,
    bins=100,
    figsize=(15, 13),
    )
```
<p align="left">
  <img width="400"  src="images/Parameter-selection-P1-Ctrl.png">
</p>
The “Median” in subplot titles represents the median node degree.

## 3. Compute cells' embeddings based on the bi-layer graph
Constrain cells' first-order proximities in a given time and also their second-order cross-time context proximities by [LINE](https://github.com/tangjianpku/LINE.git).
``` Python
scg_obj.runEmbedding(path=LINE_Path, threads=10)  # `threads` specifies the number of parallel threads for LINE embedding computation
``` 
By default, this function invokes `LINE` to execute three command lines, which generate embeddings based on:
* First-order proximity constraints for control cells.
* First-order proximity constraints for treated cells.
* Second-order proximity constraints for control and treated cells in the control-treatment bipartite graph.

**Note**: The following commands are automatically executed by `scg_obj.runEmbedding()` and do not need to be run manually.
``` bash
# Don't need to run.
# First-order embeddings for control cells
./LINE/linux/line -train ./results/P1_Ctrl_edge_weight_alpha20_raw.txt -output ./results/P1_Ctrl_1st_embeddings.txt -binary 0 -size 100 -order 1 -negative 5 -samples 500 -threads 10

# First-order embeddings for treated cells
./LINE/linux/line -train ./results/P1_Treat_edge_weight_alpha20_raw.txt -output ./results/P1_Treat_1st_embeddings.txt -binary 0 -size 100 -order 1 -negative 5 -samples 500 -threads 10

# Second-order embeddings for control and treated cells
./LINE/linux/line -train ./results/P1_Comb_edge_weight_alpha20_raw.txt -output ./results/P1_2nd_embeddings.txt -binary 0 -size 100 -order 2 -negative 5 -samples 500 -threads 10
```
**Output Files**

The function generates three cell embedding `.txt` files stored in `resultPath`. Each file follows the format:
First row: Embedding dimensions (Cell number × 100).
Subsequent rows: Embeddings for individual cells.

`P1_Ctrl_1st_embeddings.txt`: Control cell embeddings (100 columns), computed by constraining first-order proximities within the control subgraph.<br>
`P1_Treat_1st_embeddings.txt`  Treated cell embeddings (100 columns), computed by constraining first-order proximities within the treated subgraph.<br>
`P1_2nd_embeddings.txt`： Control and treated cell embeddings (200 columns), computed by constraining second-order proximities in the control-treatment bipartite graph.

The first-order and second-order proximity-based embeddings are then concatenated for control and treated cells, respectively. Each embedding has 100 dimensions, and after concatenation, the final embedding has 200 dimensions.

## 4. Cluster cells into different cell states and align them across conditions
### 4.1 Clustering
The concatenated embeddings of the first-order and second-order proximity embeddings, stored in:  
- `scg_obj.data_ctrl.obsm['SCG']` (control cells)  
- `scg_obj.data_treat.obsm['SCG']` (treated cells)  
Leiden clustering and UMAP visualization based on The concatenated embeddings is performed **separately** for control and treated cells. 

``` Python
# `res` specifies the clustering resolution.
scg_obj.scConGraphCluster(resolution_ctrl = 0.3, resolution_treat = 0.3)
``` 
The results are stored in:  
- Leiden clustering results: `scg_obj.data_ctrl.obs['SCG_cluster']` and `scg_obj.data_treat.obs['SCG_cluster']`.  
- UMAP embeddings: `scg_obj.data_ctrl.obsm['SCG_UMAP']` and `scg_obj.data_treat.obsm['SCG_UMAP']`.

To visualize the clustering results:
``` Python
scg_obj.showUMAP()
``` 
<p align="left">
  <img width="500"  src="images/SCG.png">
</p>

### 4.2 Alignment
To determine the alignment between cell clusters across different conditions, we compute two **transition probability matrices (TPMs)** using the sparser cell-cell affinity matrix (`edge_weight_comb`):
* "Transition" TPM (`scg_obj.transition_TPM`): indicates which states the cell clusters under the control condition transition to.
* "Origin" TPM (`scg_obj.origin_TPM`): indicates which states the cell clusters under the treated condition originate from.

To reduce noise, low-probability transitions are excluded based on the assumption that transitions between cell clusters typically occur with relatively low costs. The parameter `threshold_cls` sets a probability threshold: if the corresponding probabilities in both TPMs are below `threshold_cls`, they are set to 0, indicating no alignment between the respective control and treated clusters.
``` Python
transition_TPM, origin_TPM = scg_obj.Alignment(np.array(edge_weight_comb), threshold_cls=0.05)
```
To visualize the two TPMs:
``` Python
scg_obj.showHeatmap()
```
<p align="left">
  <img width="500"  src="images/Heatmap_TPMs.png">
</p>
The row names represent control clusters, the column names represent treated clusters, and the values indicate the transition/origin probabilities.

## 5. Downstream analysis
### 5.1 Drug Response Infomation
A pair of aligned control and treated cell clusters is referred to as a **flow**. For each flow, we quantitatively measure **changes in cell states and abundances**, recording the results in a **DataFrame** `DrugResponseInfo`. 

The `DrugResponseInfo` includes the following columns:

* `Flow`: represented as `Control cluster → Treated cluster`.
* `Source`: the control cluster.
* `Target`: the treated cluster.
* `Probability of Flow in Control Cluster`: the probability of a control cluster transitioning to each treated cell state, corresponding to the probability in `transition_TPM`.

* `Probability of Flow in Treated Cluster`: the probability of a treated cluster originating from each control cell state, corresponding to the probability in `origin_TPM`.

* `Percent of Flow in Control Sample`: computed as `Probability of Flow in Control Cluster` multiplied by the proportion of the source cluster in the control sample.
* `Percent of Flow in Treated Sample`: computed as `Probability of Flow in Treated Cluster` multiplied by the proportion of the target cluster in the treated sample.
* `STC`: State Transition Cost, measuring changes in cell states.
* `RAC`: Relative Abundance Change, measuring changes in relative abundances.
* `AAC`: Absolute Abundance Change, measuring changes in absolute abundances. (**Optional**: This metric is only computed if tumor burden data (e.g., volume or weight) for both the control and treated groups is available).
* `Drug Response`: classify each flow into four or three drug response types.

The calculation methods for `STC`, `RAC`, and `AAC`, as well as the criteria for drug response classification, can be found in the overview diagram at the beginning of this tutorial.

**Calculating `DrugResponseInfo`**
``` Python
DrugResponseInfo = scg_obj.DrugResponse()

# Display the DrugResponseInfo DataFrame
DrugResponseInfo
``` 
<p align="center">
  <img width="800"  src="images/DrugResponseTable_initial.png">
</p>

**Calculating AAC**  (if tumor volume/weight data is available)

`Vol_Ratio`, used as an input, represents the ratio of the average tumor volume in the treated group to the control group at day 21 in the P1 PDX experiment:
<p align="center">
  <img width="100"  src="images/formula2.png">
</p>

``` Python
Vol_Ratio = 0.2609
DrugResponseInfo['AAC'] = Vol_Ratio * DrugResponseInfo['RAC'] 
``` 

**Drug Response Type Identification**

By applying thresholds for `STC`, `RAC`, and `AAC`, a new column "**Drug Response**" is added to classify each flow into one of the following categories:

If `AAC` is available:
* Acquired resistance
* Absolutely intrinsic resistance (AIR)
* Relatively intrinsic resistance (RIR)
* Sensitivity

If `AAC` is not available:
* Acquired resistance
* Intrinsic resistance
* Sensitivity

``` Python
def assignFlowType(DrugResponse, thre_abundance=0.9, thre_STC=0.2544, Vol_Ratio=True):
    if Vol_Ratio:
        if DrugResponse["STC"] >= thre_STC:
            return "Acquired resistance"
        elif DrugResponse["AAC"] >= thre_abundance:
            return "Absolutely intrinsic resistance"
        elif DrugResponse["RAC"] >= thre_abundance:
            return "Relatively intrinsic resistance"
        else:
            return "Sensitivity"
    else:
        if DrugResponse["STC"] >= thre_STC:
            return "Acquired resistance"
        elif DrugResponse["RAC"] >= thre_abundance:
            return "Intrinsic resistance"
        else:
            return "Sensitivity"

# Add the "Flow_Type" column to DrugResponseInfo DataFrame
# The threshold for STC (thre_STC) should be determined based on the dataset
DrugResponseInfo["Drug Response"] = DrugResponseInfo.apply(lambda row: assignFlowType(row, thre_STC=0.2544, Vol_Ratio=True), axis=1)

# Display the DrugResponseInfo DataFrame
DrugResponseInfo
```
<p align="left">
  <img width="800"  src="images/DrugResponseTable.png">
</p>


### 5.2 Alluvial diagram
Flows can be visually represented using an alluvial diagram, where:
* The height of each rectangle reflects the proportion of the cell cluster in the sample.
* The sizes of the flow’s start and end correspond to `Percent of Flow in Control Sample` and `Percent of Flow in Treated Sample`.
* This diagram also serves as a visual representation of `RAC`, calculated as flow end size / flow start size.

``` Python
scg_obj.sankey(DrugResponseInfo)
``` 

<p align="left">
  <img width="200"  src="images/alluvial1.png">
</p>

### 5.3 Overall response alluvial diagram (if tumor volume/weight data is available)
**Optional**: This alluvial diagram is generated only if `Vol_Ratio` is provided.

Considering overall drug response, another alluvial diagram is generated, where:
* The overall ratio of the treated group to the control group corresponds to `Vol_Ratio`.
* The control group is set as a reference with a value of 1.
* This diagram visually represents `AAC`, the changes in absolute abundance, calculated as flow end size/ flow start size.

``` Python
scg_obj.sankey_overall(DrugResponseInfo, Vol_Ratio= Vol_Ratio)
``` 
<p align="left">
  <img width="200"  src="images/alluvial2.png">
</p>

### 5.4 Cluster-level graph
The cluster-level graph provides insights into state transitions, where STC is measured as the shortest path distance between cell clusters.

``` Python
scg_obj.showClusterGraph()
``` 
<p align="left">
  <img width="400"  src="images/ClusterGraph.png">
</p>

## 6. Optional: Evaluation of information integration ability
In [Section 1.4](#14-optional-preparation-for-evaluation), we computed clustering and UMAP visualizations using single-sample and combined-sample strategies.

**To validate the effectiveness of scConGraph in integrating both within-condition expression heterogeneity and cross-condition contextual information**, we compared it with two strategies of single-sample and combined-sample strategies. These two approaches primarily capture cell heterogeneity within a single condition and shared features across conditions, respectively. Since they represent **two extreme cases**, we expect their clustering results to exhibit distinct patterns:
* Generally, the Silhouette coefficient was higher for clustering results on their respective UMAP, where cells within a cluster are more tightly grouped and those in different clusters are more distantly separated. 
* The Silhouette scores of scConGraph clustering fall between or close to those of single and combined clustering on single or combined UMAPs, validating its effectiveness in extracting both information.
### Clustering evaluation using Silhouette score
``` Python
scg_obj.evaluateClustering()
```
<p align="left">
  <img width="500"  src="images/Evaluation1.png">
</p>

### Clustering evaluation using Calinski-Harabasz score
``` Python
scg_obj.evaluateClustering(score_type='calinski_harabasz_score')
```
<p align="left">
  <img width="500"  src="images/Evaluation2.png">
</p>

### Ensuring a fair comparison
To ensure comparability, it is recommended to adjust the number of clusters obtained under single, combined, and scConGraph strategies to be similar. Referencing [Section 1.4](#14-optional-preparation-for-evaluation), this can be achieved by tuning the clustering resolutions of `res_comb`, `res_ctrl`, and `res_treat`. Once the resolutions are selected, update the scConGraph object:
``` Python
scg_obj_copy.runClustering(resolution_comb = res_comb, resolution_ctrl = res_ctrl, resolution_treat = res_treat)

# # Transfer clustering results to scg_obj
scg_obj.data_ctrl.obs['leiden_single'] = scg_obj_copy.data_ctrl.obs['leiden_single'].copy()
scg_obj.data_ctrl.obs['leiden_comb'] = scg_obj_copy.data_ctrl.obs['leiden_comb'].copy()

scg_obj.data_treat.obs['leiden_single'] = scg_obj_copy.data_treat.obs['leiden_single'].copy()
scg_obj.data_treat.obs['leiden_comb'] = scg_obj_copy.data_treat.obs['leiden_comb'].copy()
```
**Note**:
This step is necessary because the neighbor graph in scanpy object (`obsp: 'connectivities', 'distances'`) used for clustering and UMAP has already been reconstructed based on scConGraph embeddings.

## 7. Save results
To save the **scConGraph object** and **DrugResponseInfo DataFrame**, use the following commands:

``` Python
import pickle
with open(resultPath + '/scConGraph_obj.pkl', 'wb') as f:
    pickle.dump(scg_obj, f)

DrugResponseInfo.to_csv(resultPath + "/DrugResponseInfo.csv", index=False)
```
To reload the scConGraph object, use:
``` Python
import pickle
with open(resultPath +  '/scConGraph_obj.pkl', 'rb') as f:
    scg_obj = pickle.load(f)
```

## 8. Applications
In addition to the six pairs of PDAC samples analyzed in the study, we further applied the algorithm to **other cancer types** and tested it on **tumor microenvironment data under chemotherapy**.
### 8.1 Application to Other Tumor Samples
#### 8.1.1 Glioblastoma PDXs under control and chemoradiotherapy conditions
The data were obtained from the following study:

Qazi, M.A. et al. Characterization of the minimal residual disease state reveals distinct evolutionary trajectories of human glioblastoma. Cell Reports 40 (2022).

The processed scConGraph objects are stored in the "scConGraph_applications" folder in the [cloud](https://cloud.tsinghua.edu.cn/d/63ff224544874971b0dd/) and can be used to explore the structure and results of the scConGraph object.

``` Python
import scConGraph as scg
import pickle
resultPath = "./results/GSE195682_GBM_PDX_chemo_MBT06/"

with open(resultPath +  '/scConGraph_obj_final.pkl', 'rb') as f:
    scg_obj = pickle.load(f)

scg_obj.showUMAP()
scg_obj.showHeatmap()

plt.rcParams['figure.dpi'] = 300
DrugResponseInfo = scg_obj.DrugResponse()
scg_obj.sankey(DrugResponseInfo)
```

<p align="left">
  <img width="500"  src="images/GBM_SCG.png">
</p>

<p align="left">
  <img width="500"  src="images/GBM_Heatmap_TPMs.png">
</p>

<p align="left">
  <img width="150"  src="images/GBM_alluvial1.png">
</p>

``` Python
scg_obj.evaluateClustering(score_type='silhouette_score')
scg_obj.evaluateClustering(score_type='calinski_harabasz_score')
```
<p align="left">
  <img width="500"  src="images/GBM_Evaluation1.png">
</p>
<p align="left">
  <img width="500"  src="images/GBM_Evaluation2.png">
</p>

#### 8.1.2 High-grade serous ovarian cancer tissue samples before and after chemotherapy
The data were obtained from the following study:

Zhang, K. et al. Longitudinal single-cell RNA-seq analysis reveals stress-promoted chemoresistance in metastatic ovarian cancer. Science Advances 8, eabm1831 (2022).

The processed scConGraph objects are stored in the "scConGraph_applications" folder in the [cloud](https://cloud.tsinghua.edu.cn/d/63ff224544874971b0dd/).

``` Python
import scConGraph as scg
import pickle
resultPath = "./results/GSE165897_EOC733_tumor/"

with open(resultPath +  '/scConGraph_obj_final.pkl', 'rb') as f:
    scg_obj = pickle.load(f)

scg_obj.showUMAP()
scg_obj.showHeatmap()

plt.rcParams['figure.dpi'] = 300
DrugResponseInfo = scg_obj.DrugResponse()
scg_obj.sankey(DrugResponseInfo)
```

<p align="left">
  <img width="500"  src="images/HGSOC_SCG.png">
</p>

<p align="left">
  <img width="500"  src="images/HGSOC_Heatmap_TPMs.png">
</p>

<p align="left">
  <img width="150"  src="images/HGSOC_alluvial1.png">
</p>

``` Python
scg_obj.evaluateClustering(score_type='silhouette_score')
scg_obj.evaluateClustering(score_type='calinski_harabasz_score')
```
<p align="left">
  <img width="500"  src="images/HGSOC_Evaluation1.png">
</p>
<p align="left">
  <img width="500"  src="images/HGSOC_Evaluation2.png">
</p>

### 8.2 Application to Tumor Microenvironment
To demonstrate scConGraph's utility for studying tumor microenvironment (TME) dynamics under therapy, we analyzed paired scRNA-seq samples of TME cells from a colorectal cancer patient collected before and during immunotherapy. The data were obtained from the following study:

Chen, Y. et al. Spatiotemporal single-cell analysis decodes cellular dynamics underlying different responses to immunotherapy in colorectal cancer. Cancer Cell 42, 1268-1285.e1267 (2024).



``` Python
import pickle
resultPath = "./results/GSE236581_CRC_TME/"

with open(resultPath +  '/scConGraph_obj_final.pkl', 'rb') as f:
    scg_obj = pickle.load(f)

scg_obj.showHeatmap()
```
<p align="left">
  <img width="500"  src="images/TME_Heatmap_TPMs.png">
</p>

scConGraph effectively aligned TME cells and qualified their state and abundance changes under treatment, providing valuable insights into TME dynamics.

<p align="left">
  <img width="800"  src="images/TME_test.jpg">
</p>