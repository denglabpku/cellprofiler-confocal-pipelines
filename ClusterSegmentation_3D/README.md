# Confocal Cluster Segmentation Pipeline using CellProfiler

Zuhui Wang

__Example dataset__: E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260530_SPT5短时间

This pipeline is designed to quantify single channel cluster numbers/intensity/sizes obtained from Nikon NSPARC confocal microscopy. The pipeline consists of the following steps:

1. **Prepare image stack input**: Run *script_prepareForCellProfiler.m* to split multi channel image stacks into single image stacks. Usually the image stacks contains 405 (DAPI) channel and another channel that contains clusters of interest.
2. **Cluster Segmentations**: Run *3D_ClusterInNucleus_20260602_Zstep200_C561.cpproj* in CellProfiler that crop each cell nucleus and the clusters inside the nucleus. We intentionally removed clusters smaller than the diffraction-limited resolution of the confocal microscope (0.2 × 0.2 × 0.6 μm) were removed by size filtering.
3. **Result summary**: Run *script_plots.m* to show cluster numbers/intensity/sizes in plots and save summary into csv.