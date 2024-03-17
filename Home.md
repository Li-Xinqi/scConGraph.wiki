# scConGraph
scConGraph is a scalable cross-time Context Graph model for reconstructing tumor cell dynamic responses from paired perturbed or time-seiries single-cell transcriptomics. 

<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/bf948041-ed83-4df8-b487-ebe81c6e9a43">
</p>

In this tutorial, we will show the `scConGraph` framework using two scRNA-seq samples from paired control and gemcitabine-treated PDAC PDXs (P3 samples in the article). 

## Prepare
Firstly, we set the following basic information: 
* `run_label`: The name of dataset. 
* `pre_name`: The name of the control scRNA-seq data. 
* `pos_name`: The name of the treated scRNA-seq data. 
* `savePath`: A path to save the analysis results. 
* `LINEpath`: The path of LINE toolkit in LINUX version (installed from [LINE](https://github.com/tangjianpku/LINE/tree/master/linux)) . 
``` Python
import os
import scanpy as sc
import scConGraph

runLabel = "P1"   
pre_name = 'Ctrl' # control
pos_name = 'Gemc' # gemcitabine-treated
dataPath = "./data/"
resultPath = "./results/" + runLabel
LINEpath = './LINE/linux/line '

if not os.path.exists(resultPath):
    os.makedirs(resultPath)
```

## 0. Create a scConGraph object

The input data of `scConGraph` is a combined scanpy object (adata), containing the scRNA-seq data of both control and treated conditions. 
scConGraph object 

The steps of preprocess, quality control, normalization, feature selection (highly variable genes identification) should be perfromed in advance. 

The cell annotation information adata.obs should contain a column (input as parameter key in the function createscConGraphObj) to indicate the time point or condition information. 

``` Python
scg_obj = scConGraph.createScConGraphObj(
    sc_obj_comb = adata, 
    run_label = runLabel, 
    key = 'Conditions', 
    pre_name = pre_name, pos_name = pos_name, 
    cls_prefixes = ['Ctrl', 'Gemc'],   # The prefixes of the cluster labels at control and treated conditions.
    savePath = resultPath
)
# View combined samples, control samples, and treated samples as three scanpy objects in the scConGraph object.
print(scg_obj.data_comb)
print(scg_obj.data_ctrl)
print(scg_obj.data_treat)
```
Perform principal component analysis (PCA), clustering, and UMAP visualization on these three objects. The clustering and UMAP results for combined and single samples will be used for evaluating the effectiveness of scConGraph. 
``` Python
# Use 40 principal components by default.
scConGraph.proProcess(scg_obj)
cls_resolutions = 0.5
scConGraph.runClustering(scg_obj,cls_resolutions)
```
## 1. Construct a control-treatment bi-layer graph by cells' expression similarities
In the control-treatment bi-layer graph, nodes represent single cells under different conditions and edges represent given-time or cross-time expression similarities. The given-time edge weights, connecting cells within the same condition, are calculated based on the feature space spanned by the heterogeneous cells in the given time (PCA in data_ctrl or data_treat), while the cross-time weights for cells across different conditions are derived from their shared feature space (PCA in data_comb).

``` Python
# The `edge_weight_comb` represent the cross-time weights, while the `edge_weight_ctrl` and `edge_weight_ctrl` represent the given-time weights for control and treated conditions, respectively. These weights are saved in the `resultPath`, structured with three columns: source node, target node, and weights.
edge_weight_comb,edge_weight_ctrl,edge_weight_treat=scConGraph.calculateAffinity(scg_obj)
``` 
## 2. Compute cells' embeddings based on the bi-layer expression similarity graph
Constrain cells' first-order proximities in a given time and also their second-order cross-time context proximities by [LINE](https://github.com/tangjianpku/LINE.git).
``` Python
scConGraph.ALINE(LINEpath)
``` 
## 3. Cluster cells into different cell states and align them across time-points
Perform clustering based on the contatenated embeddings of the first-order and second-order proximity embeddings.  
To determine the alignment between cell populations under different conditions, two transition probability matrices (TPMs) are calculated based on the cell-cell expression similarity matrix. The “transition” TPM indicates “which state the cell populations under the control condition transition to”, while the “origin” TPM indicates “which state the cell populations under the treated condition originate from”. Low probabilities in the TPMs are considered noise and excluded, under the assumption that transitions between cell populations typically occur with relatively low costs.
``` Python
# The `size_1ord` and `size_2ord` represent the dimensions of the first-order and second-order proximity embeddings, respectively.  
# The `res` is the resolution of clustering.
scConGraph.ConGraphCluster(scg_obj, size_1ord=100, size_2ord=100, res = 0.3)
align_pre,align_pos=scConGraph.cls2cls(scg_obj,np.array(edge_weight_comb))
``` 
``` Python
scConGraph.showUMAP(scg_obj)
``` 
<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/d40414a2-1b3d-4890-ade1-dc2949718c71">
</p>

``` Python
scConGraph.showHeatmap(align_pre,align_pos)
```

<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/287c0300-6ea4-4557-812f-4861001452c6">
</p>

## 4. Downstream analysis
Use silhouette score to evaluate the clustering performance of extracting features from both single and shared spaces. This method helps identify cell populations that share both similar “given-time contents” and “cross-time contexts”.
``` Python
scConGraph.showScore(scg_obj, 'silhouette_score')
``` 
<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/bfdb294f-6dbd-4027-b021-9eaa87a76b60">
</p>

The cluster-level plot visualizes the relative similarities in gene expressions among different cell populations.

``` Python
scConGraph.clusterlevel(scg_obj)
``` 

<p align="center">
  <img width="600"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/71cc7dba-d82a-4e71-a020-2cb8ac1f1574">
</p>

The alluvial diagram represents the alignment between control and treated cell populations.
``` Python
scConGraph.sankey(scg_obj,np.array(edge_weight_comb))
``` 

<p align="center">
  <img width="200"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/7880f9dc-1aad-48f3-a16a-bc6c13129013">
</p>

Integrate the overall drug response index TGI% (Tumor growth Inhibition).
``` Python
TGI = 0.3963
scConGraph.sankey(scg_obj,np.array(edge_weight_comb), TGI = 0.3963, Option = "Overall")
``` 
<p align="center">
  <img width="200"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/fe342c6d-a43d-4ad3-ae84-7f5cf2dc139a">
</p>

Identification of drug responses

``` Python
table=scConGraph.drugresponse(scg_obj,np.array(edge_weight_comb), TGI = 0.3963)
``` 

Flow | Sample | Source (Control) | Target (Treated) | Probability of Flow in Control Cluster | Probability of Flow in Gemcitabine-treated Cluster | Percent of Flow in Control Sample | Percent of Flow in Gemcitabine-treated Sample | STC | RAC_score | AAC_score | Drug Response Type
-- | -- | -- | -- | -- | -- | -- | -- | -- | -- | -- | --
P3:   C0->G0 | P3 | P3_C0 | P3_G0 | 0.785795815 | 0.793429853 | 0.401268231 | 0.449061854 | 8.53E-05 | 1.1191064 | 0.67560455 | Relatively Intrinsic Resistance
P3: C0->G1 | P3 | P3_C0 | P3_G1 | 0.214204185 | 0.180652632 | 0.109383803 | 0.045290858 | 0.488587 | 0.4140545 | 0.24996471 | Acquired Resistance
P3: C1->G0 | P3 | P3_C1 | P3_G0 | 0.142654841 | 0.095446934 | 0.036653729 | 0.054020626 | 0.519251 | 1.4738098 | 0.88973898 | Acquired Resistance
P3: C1->G1 | P3 | P3_C1 | P3_G1 | 0.857345159 | 0.477802028 | 0.220286232 | 0.119788256 | 0.002722 | 0.5437846 | 0.32828275 | Sensitivity
P3: C2->G1 | P3 | P3_C2 | P3_G1 | 0.195651187 | 0.090584351 | 0.027661465 | 0.02271012 | 0.583389 | 0.8210021 | 0.49563894 | Acquired Resistance
P3: C2->G2 | P3 | P3_C2 | P3_G2 | 0.804348813 | 1 | 0.113720071 | 0.155042413 | 0.005867 | 1.3633689 | 0.82306583 | Relatively Intrinsic Resistance
P3: C3->G0 | P3 | P3_C3 | P3_G0 | 0.13002599 | 0.111123213 | 0.011835807 | 0.062893015 | 0.710154 | 5.313792 | 3.20793625 | Acquired Resistance
P3: C3->G1 | P3 | P3_C3 | P3_G1 | 0.341935758 | 0.25096099 | 0.031125205 | 0.062917647 | 0.498738 | 2.0214372 | 1.22034165 | Acquired Resistance
P3: C3->G3 | P3 | P3_C3 | P3_G3 | 0.528038252 | 1 | 0.048065457 | 0.028275212 | 0.017162 | 0.5882647 | 0.3551354 | Sensitivity

