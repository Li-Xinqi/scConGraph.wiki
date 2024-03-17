# scConGraph
scConGraph is a scalable cross-time Context Graph model for reconstructing tumor cell dynamic responses from paired perturbed or time-seiries single-cell transcriptomics. 

<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/bf948041-ed83-4df8-b487-ebe81c6e9a43">
</p>

In this tutorial, we will show the `scConGraph` framework using two scRNA-seq samples from paired control and gemcitabine-treated PDAC PDXs (P1 samples in the article). 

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
## 2. Construct a control-treatment bi-layer graph by cells' expression similarities

``` Python
edge_weight_comb,edge_weight_ctrl,edge_weight_treat=scConGraph.calculateAffinity(scg_obj)
``` 
## 3. Compute cells' embeddings based on the bi-layer expression similarity graph
``` Python
scConGraph.ALINE(LINEpath)
``` 
## 4. Cluster cells into different cell states and align them across time-points.
``` Python
# The `size_1ord` and `size_2ord` represent the dimensions of the first-order and second-order proximity embeddings, respectively.  
# The `res` is the resolution of clustering.
scConGraph.ConGraphCluster(scg_obj, size_1ord=100, size_2ord=100, res = 0.3)
align_pre,align_pos=scConGraph.cls2cls(scg_obj,np.array(edge_weight_comb))
``` 
### 5. Downstream analysis
``` Python
scConGraph.showUMAP(scg_obj)
scConGraph.showHeatmap(align_pre,align_pos)
scConGraph.showScore(scg_obj, 'silhouette_score')
``` 
