# Overview
This repository contains two parts. **ClusterSegmentation_3D** contains codes for segment protein cluster in single channel. **Colocalization_nMDP_3D** contains codes for analyze colocalization of clusters between two channels using nMDP analysis.

Written by Zuhui Wang.

# Dependent Softwares/Packages
The code has been tested in CellProfiler 4.2.8.

Dependent matlab package: bfmatlab, which can be downloaded from [here](https://www.openmicroscopy.org/bio-formats/downloads/).

# Methods Explanation
**CellProfiler-based confocal imaging analysis**

RPB1 clusters (or any other protein clusters that sizes are above confocal resolution) segmentation and intensity quantification were performed using a custom CellProfiler pipeline. Before segmentation, chromatic drift between fluorescence channels was corrected by registering multichannel image stacks to the 561-nm channel using 0.1-μm TetraSpeck microspheres (Thermo Fisher, T7279). Images were then imported into CellProfiler, assigned channel names, and grouped according to image metadata. For cell or nuclear segmentation, the DAPI channel from fixed-cell confocal images, or the TMR channel from live-cell confocal images, was first intensity-rescaled, resized, median-filtered, and thresholded using a global robust background method. Binary masks were generated from the thresholded images, followed by object filling, erosion, watershed-based object separation, and size/shape filtering to obtain final cell or nuclear masks.

Cluster segmentation was then performed within the corresponding cellular masks. The RPB1 channel was intensity-rescaled and median-filtered, followed by Sauvola adaptive thresholding to identify local RPB1-enriched clusters. Thresholded regions were then converted into individual cluster objects, and clusters smaller than the diffraction-limited resolution of the confocal microscope (0.2 × 0.2 × 0.6 μm) were removed by size filtering. Clusters were then related to their parent nucleus, and intensity and size measurements were extracted for both individual clusters and parent nucleus regions.

For cluster-based colocalization analysis, clusters in each fluorescence channel were segmented from three-dimensional image stacks as described above. A region of interest (ROI) was defined as the union of the segmented cluster masks from the two channels. Within this ROI, voxel intensities from the RPB1 channel and the second protein channel were used to calculate the normalized mean deviation product (nMDP):

$nMDP=\frac{\left(I_{RPB1}-\bar{I_{RPB1}}\right)\left(I_{Other}-\bar{I_{Other}}\right)}{\left(I_{RPB1,max}-\bar{I_{RPB1}}\right)\left(I_{Other,max}-\bar{I_{Other}}\right)}$

where $I_{RPB1}$ and $I_{Other}$ are voxel intensities from the Halo-RPB1 channel and other protein channel, and $\overline{I_{RPB1}}$, $\overline{I_{Other}}$, $I_{RPB1,\max}$, and $I_{Other,\max}$ were mean intensities and maximal intensities calculated within the ROI. 

The $I_{corr}$ value was then calculated as the fraction of ROI voxels with positive nMDP values:

$I_{corr}=\frac{N\left(nMDP_{ROI}\gt 0\right)}{N\left(ROI\right)}$

where $N\left(ROI\right)$ is the total number of voxels in the union cluster mask. Thus,  represents the fraction of segmented cluster voxels in which the two channels show positively correlated intensity deviations relative to their ROI mean intensities.

For detailed instructions, see *README.md* in each folder.


