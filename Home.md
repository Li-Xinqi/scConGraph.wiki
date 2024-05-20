# scConGraph
scConGraph is a scalable cross-time Context Graph model for reconstructing tumor cell dynamic responses from paired perturbed or time-seiries single-cell transcriptomics. 

<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/bf948041-ed83-4df8-b487-ebe81c6e9a43">
</p>

In this tutorial, we will show the `scConGraph` framework using two scRNA-seq samples from paired control and gemcitabine-treated PDAC PDXs (P3 samples in the article). 

## Prepare
Firstly, we set the following basic information: 
* `run_label`: The name of dataset. 
* `ctrl_name`: The name of the control scRNA-seq data. 
* `treat_name`: The name of the treated scRNA-seq data. 
* `resultPath`: A path to save the analysis results. 
* `LINE_Path`: The path of LINE toolkit in LINUX version (installed from [LINE](https://github.com/tangjianpku/LINE/tree/master/linux)) . 
``` Python
import os
import scanpy as sc
import scConGraph

runLabel = "P1"   
ctrl_name= 'Ctrl' # control
treat_name = 'Gemc' # gemcitabine-treated
resultPath = "./results/" + runLabel + "/"
LINE_Path = './LINE/linux/line'

if not os.path.exists(resultPath):
    os.makedirs(resultPath)
```

## 0. Create a scConGraph object

The input data of `scConGraph` is a combined scanpy object (adata), containing the scRNA-seq data of both control and treated conditions. 
scConGraph object 

The steps of preprocess, quality control, normalization and log-transformation should be perfromed in advance. 

The cell annotation information adata.obs should contain a column (input as parameter key in the function createscConGraphObj) to indicate the time point or condition information. 

``` Python
scg_obj = createScConGraphObj(
    sc_obj_comb = adata, 
    key = 'conditions', 
    ctrl_name = ctrl_name, treat_name = treat_name, 
    runLabel = runLabel, 
    resultPath = resultPath
)
# View combined samples, control samples, and treated samples as three scanpy objects in the scConGraph object.
print(scg_obj.data_comb)
print(scg_obj.data_ctrl)
print(scg_obj.data_treat)
```
Perform principal component analysis (PCA), clustering, and UMAP visualization on these three objects. The clustering and UMAP results for combined and single samples will be used for evaluating the effectiveness of scConGraph. 
``` Python
# Use 40 principal components by default.
scg_obj.preProcess()
res_comb = 0.4
res_ctrl = 0.45
res_treat = 0.45
scg_obj.runClustering(resolution_comb = res_comb, resolution_ctrl = res_ctrl, resolution_treat = res_treat)
```
## 1. Construct a control-treatment bi-layer graph by cells' expression similarities
In the control-treatment bi-layer graph, nodes represent single cells under different conditions and edges represent given-time or cross-time expression similarities. The given-time edge weights, connecting cells within the same condition, are calculated based on the feature space spanned by the heterogeneous cells in the given time (PCA in data_ctrl or data_treat), while the cross-time weights for cells across different conditions are derived from their shared feature space (PCA in data_comb).

``` Python
# The `edge_weight_comb` represent the cross-time weights, while the `edge_weight_ctrl` and `edge_weight_ctrl` represent the given-time weights for control and treated conditions, respectively. These weights are saved in the `resultPath`, structured with three columns: source node, target node, and weights.
edge_weight_comb = scg_obj.calculateAffinity()
``` 
## 2. Compute cells' embeddings based on the bi-layer expression similarity graph
Constrain cells' first-order proximities in a given time and also their second-order cross-time context proximities by [LINE](https://github.com/tangjianpku/LINE.git).
``` Python
scg_obj.runEmbedding(path = LINE_Path)
``` 
## 3. Cluster cells into different cell states and align them across time-points
Perform clustering based on the contatenated embeddings of the first-order and second-order proximity embeddings.  
To determine the alignment between cell populations under different conditions, two transition probability matrices (TPMs) are calculated based on the cell-cell expression similarity matrix. The “transition” TPM indicates “which state the cell populations under the control condition transition to”, while the “origin” TPM indicates “which state the cell populations under the treated condition originate from”. Low probabilities in the TPMs are considered noise and excluded, under the assumption that transitions between cell populations typically occur with relatively low costs.
``` Python
# The `size_1ord` and `size_2ord` represent the dimensions of the first-order and second-order proximity embeddings, respectively.  
# The `res` is the resolution of clustering.
scg_obj.scConGraphCluster(resolution_ctrl = 0.3, resolution_treat = 0.3)
transition_TPM, origin_TPM = scg_obj.Alignment(np.array(edge_weight_comb), threshold_cell= 0.05, threshold_cls=0.05 )
``` 
``` Python
scg_obj.showUMAP()
``` 
<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/d40414a2-1b3d-4890-ade1-dc2949718c71">
</p>

``` Python
scg_obj.showHeatmap()
```

<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/287c0300-6ea4-4557-812f-4861001452c6">
</p>

## 4. Downstream analysis

The cluster-level plot visualizes the relative similarities in gene expressions among different cell populations.

``` Python
scg_obj.showClusterGraph()
``` 

<p align="center">
  <img width="600"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/71cc7dba-d82a-4e71-a020-2cb8ac1f1574">
</p>

The alluvial diagram represents the alignment between control and treated cell populations.
``` Python
DrugResponseInfo = scg_obj.DrugResponse()
scg_obj.sankey(DrugResponseInfo)
``` 

<p align="center">
  <img width="200"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/7880f9dc-1aad-48f3-a16a-bc6c13129013">
</p>

