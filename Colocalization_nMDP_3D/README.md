# Confocal Colocalization Analysis Pipeline using CellProfiler followed by nMDP analysis

Zuhui Wang

__Example dataset__: E:\Denglab-DataCenter\ChenFei_INTAC_temp\20260525_共定位统计\共定位统计\CDK9_JF549

This pipeline is designed to analyze  two channel images, such as those obtained from Nikon NSPARC confocal microscopy using 561 and 638 laser lines, and want to calculate 3D colocalization using nMDP analysis. The pipeline consists of the following steps:

1. **Beads Image Preprocessing**: Run *ij_split_image_channe.ijm* to split multi-channel beads image stacks into separate channel image stacks. Then make folders to save downstream TrackMate localization results and step 2 XML from each channel.
2. **Obtain TrackMate Localization XML**: Maunally run TrackMate on a beads image sample and export the localization settings as XML. Then save the XML in each manually created folder from step 1.
3. **Batch Run Beads Localizations**: Run *ij_batch_TrackMate_localization.py* and choose the corresponding XML to do TrackMate in selected beads images in batch. **Remember to check each localizations and careful when the subpixel localization is equal to a number with short decimal like 1.0/1.5/2 etc, this could indicate bad localizations, check with raw image and remove those results.**
4. **Image Alignment**: Run *script_beads_alignment_2or3Ch_codex.m* section "%% REGISTRATION IMAGE using ND2 stacks, also pad black image at begin and end frame" to align the multi-channel image stacks using the beads alignment transformation matrix, also padding with black frames. Remember to set start_slice and end_hold_slice correctly to keep frames with signals, this is important for colocalization since background will contribute to pixel intensity based colocalization analysis.
5. **Image ROI Cropping**: Run *3D_nucleus_segment_Zstep200_20260527.cpproj* in CellProfiler to crop each cell nucleus and labeled cluster ROI in each nucleus. We intentionally removed clusters smaller than the diffraction-limited resolution of the confocal microscope (0.2 × 0.2 × 0.6 μm) were removed by size filtering.
6. **nMDP Analysis**: Run *script_nMDP_cluster_colocalization* to calculate "normalized mean deviation product (nMDP)" between the detected cluster ROIs of each channel and also calculate correlation index (I_corr). See *Jaskolski F, Mulle C, Manzoni O J. An automated method to quantify and visualize colocalized fluorescent signals.[J]. Journal of neuroscience methods, 2005, 146(1): 42-49.* for more detail of this method.
7. **Result summary**: Run *script_plots.m* to show the merged results from different samples.


