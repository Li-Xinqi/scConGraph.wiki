# scConGraph
scConGraph is a scalable cross-time Context Graph model for reconstructing tumor cell dynamic responses from paired perturbed or time-seiries single-cell transcriptomics. 

<p align="center">
  <img width="800"  src="https://github.com/Li-Xinqi/scConGraph/assets/53567070/bf948041-ed83-4df8-b487-ebe81c6e9a43">
</p>

In this tutorial, we will show the `scConGraph` framework using two scRNA-seq samples from paired control and gemcitabine-treated PDAC PDXs (P1 samples in the article). 

## 0. Prepare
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
pos_name = 'Gemc' #gemcitabine-treated
dataPath = "./data/"
resultPath = "./results/" + runLabel
LINEpath = './LINE/linux/line '

if not os.path.exists(resultPath):
    os.makedirs(resultPath)
```

## 1. Create a scConGraph object

The input data of `scConGraph` is a combined scanpy object (adata), containing the scRNA-seq data of both control and treated conditions. 
scConGraph object 

``` Python
scg_obj = scConGraph.createScConGraphObj(
    sc_obj_comb = adata, 
    run_label = runLabel, 
    key = 'Conditions', 
    pre_name = pre_name, pos_name = pos_name, 
    cls_prefixes = ['Ctrl', 'Gemc'],   # The prefixes of the cluster labels at control and treated conditions.
    savePath = resultPath
)
```







.