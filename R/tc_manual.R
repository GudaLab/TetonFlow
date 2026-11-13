# =============================================================================
# R/tc_manual.R
#
# Manual page of TetonFlow (same layout as ScMDAVis and the other SpatioProfiler apps,
# R/davis_common.R davis_man_*): for each menu page the menu screenshot
# (www/manual/<Page>_menu.png), what the page does, every control with the
# value used in the reference run (TC_MANUAL_RUN, R/tc_manual_run.R, read from
# the run's Run Log), example figures of the run (www/manual/results) and the
# time it took; for every page also its Input and its Output files (as named
# in the Bulk Downloads export). Reference run: Results/TetonFlow_export
# (4 November 2026; HeLa, untreated vs lambda phosphatase, Element run ACE-3376).
# =============================================================================

tc_man_app_dir <- function() if (exists("APP_DIR")) get("APP_DIR") else getwd()

tc_man_value <- function(step, label) {
  v <- TC_MANUAL_RUN$values[[step]]
  if (is.null(v) || !label %in% names(v)) return("")
  htmltools::htmlEscape(as.character(v[[label]]))
}
# rows: list(c(control label, description)); values from the run's Run Log
tc_man_rows <- function(step, rows) {
  davis_man_params(lapply(rows, function(r) c(r[[1]], r[[2]], tc_man_value(step, r[[1]]))), value_label = "Reference run")
}
tc_man_secs <- function(s) {
  s <- suppressWarnings(as.numeric(s))
  if (!length(s) || !is.finite(s)) return("not timed")
  if (s < 5) return("a few seconds")
  if (s < 60) return(sprintf("about %d s", as.integer(round(s / 5) * 5)))
  m <- s / 60
  if (m < 10) sprintf("about %.1f min", m) else sprintf("about %d min", as.integer(round(m)))
}
tc_man_time <- function(step, note = NULL) {
  t <- TC_MANUAL_RUN$times
  if (!step %in% names(t)) return(NULL)
  davis_man_time(paste0(tc_man_secs(t[[step]]), " in the reference run (21,273 HeLa cells, 338 RNA, 25 protein and 25 phospho targets)",
                        if (!is.null(note)) paste0("; ", note), "."))
}
tc_man_shot <- function(file, caption = NULL) {
  if (!file.exists(file.path(tc_man_app_dir(), "www", "manual", file))) return(NULL)
  src <- paste("manual", file, sep = "/")
  tags$figure(style = "display:inline-block; vertical-align:top; margin:6px 14px 14px 0; max-width:420px; width:100%",
    tags$a(href = src, target = "_blank",
      tags$img(src = src, loading = "lazy", alt = caption %davis_or% file,
               style = "width:100%; border:1px solid #d6d9de; border-radius:6px; box-shadow:0 1px 4px rgba(0,0,0,.12)")),
    if (!is.null(caption)) tags$figcaption(style = "color:#666; font-size:12px; padding-top:4px", caption))
}
tc_man_results <- function(step, note = NULL) {
  davis_man_results(TC_MANUAL_RUN$results[[step]], note = note, dir = "manual/results", run = "reference",
                    app_dir = tc_man_app_dir())
}

tc_man_sections <- function() {
  P <- davis_man_p; O <- davis_man_outputs
  list(
    davis_man_sec("Input and output formats", icon_name = "file-lines",
      davis_man_h("Input formats"),
      davis_man_params(list(
        c("Cells2Stats folder (.zip)", "The run folder (or its parent) zipped; members are found at any depth. Minimum: <code>RawCellStats.parquet</code> (one row per cell: counts of every RNA / protein / phospho target, morphology features, well, tile and position); <code>RunManifest.json</code> adds the well labels, <code>RunStats.json</code> the vendor's per-well QC.", ""),
        c("Separate files", "The same files selected together; keep the vendor's file names (each is recognised by name).", ""),
        c("Design table (optional)", "<b>CSV, TSV or XLSX</b> with one row per well (well, condition, replicate, time ...); replaces the manifest labels.", ""),
        c("Condition colours (optional)", "<b>JSON or CSV</b> mapping each condition to a colour.", ""),
        c("Contrast table (Batch Comparisons)", "<b>CSV</b> of the contrasts to run (group 1, group 2, factor).", ""),
        c("Module sets (Markers and DE)", "<b>GMT</b> / text file of your own signalling modules.", ""))),
      davis_man_h("Output formats"),
      davis_man_params(list(
        c("Figures", "Every figure box has a download: PNG, <b>JPG</b>, TIFF, PDF, SVG, BMP, EPS or PS, with width, height and dpi for the raster formats; PDF / SVG / EPS / PS are vector formats.", ""),
        c("Tables", "Every table downloads as <b>CSV</b> (comma-separated, UTF-8, one header row).", ""),
        c("Bulk Downloads export", "One folder per menu page (named as in the sidebar) with its figures (<code>.jpg</code> or the chosen format) and tables (<code>.csv</code>); Batch Comparisons has one subfolder per contrast. At the root: <code>RUN_REPORT.txt</code>, <code>EXPORT_LOG.txt</code> and <code>CONSOLE_LOG.txt</code>; <code>Run Log/run_actions.csv</code> and <code>run_log.txt</code>; <code>Session Info/session_info.txt</code>, <code>session_packages.csv</code>, <code>session_settings.csv</code>. The file names in the sections below are those of the export.", ""),
        c("Processed run", "The analysed run (cells, assays, clusters, labels, embeddings) can be saved as <b>.rds</b> on Bulk Downloads and loaded again.", "")))),

    davis_man_sec("Cytoprofiling Analysis > Data Upload", collapsed = FALSE, icon_name = "upload",
      tc_man_shot("Data_Upload_menu.png", "Data Upload menu"),
      P("Loads a Teton Cytoprofiling (Element AVITI24) run: the Cells2Stats output folder as a .zip, the individual files, or one of the built-in examples (downloaded on first use from gudalab-rtools.net/TetonFlow/example/). The validation report lists every expected file; the sample sheet maps wells to conditions and replicates and can be edited in the app."),
      davis_man_input("a Cells2Stats output folder of an Element AVITI24 Teton run (zipped, or its files selected together) or a built-in example; optionally a design table and condition colours."),
      tc_man_rows("data", list(
        c("Which example", "HeLa untreated vs lambda phosphatase, or A549 IL-1beta time course x CRISPR screen."),
        c("How much to load", "All cells, or a stratified cap (proportional within every well) to save memory."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("design_plate_map.jpg", "Figure", "Plate map of the wells coloured by condition."),
        c("design_label_mismatch.jpg", "Figure", "Manifest labels against the applied design (when a design table is used)."),
        c("validation_report.csv", "Table (CSV)", "One row per expected file: pattern, role, status (found / missing) and detail."),
        c("panel_annotation.csv", "Table (CSV)", "Panel targets: batch, target, sequence, polonies, mismatch % and class (RNA, protein, phospho ...)."),
        c("column_classes.csv", "Table (CSV)", "Every column of RawCellStats: class, batch, library, feature, compartment, morphology family and stain."),
        c("design_wells.csv", "Table (CSV)", "One row per well: condition, replicate, cells, time, cell type and source of the label."),
        c("label_mismatch.csv", "Table (CSV)", "Manifest groups against design conditions (wells, cells, %)."))),
      tc_man_results("data"),
      tc_man_time("data")),

    davis_man_sec("Cytoprofiling Analysis > Quality Control", icon_name = "filter",
      tc_man_shot("Quality_Control_menu.png", "Quality Control menu"),
      P("Cell-level and well-level QC: segmentation size, assigned counts, guide confidence, and flow-cell position effects. Apply to the run commits the filter."),
      davis_man_input("the loaded cells (all assays) with their per-cell segmentation and assignment metrics."),
      tc_man_rows("qc", list(
        c("Min cell area (um2)", "Smallest cell kept."),
        c("Min nuclear area (um2)", "Smallest nucleus kept."),
        c("Min assigned counts", "Cells with fewer assigned counts are removed."),
        c("Min guide confidence", "For CRISPR screens: minimum guide assignment confidence."),
        c("Min assigned fraction", "Minimum fraction of counts assigned to targets."),
        c("Require a segmented nucleus", "Remove cells without a nucleus."),
        c("Drop wells under 200 cells", "Remove sparse wells."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("qc_cell_level*.jpg", "Figure", "Distributions of cell area, nuclear area, assigned counts and assigned fraction per well."),
        c("qc_cells_per_well.jpg", "Figure", "Cells per well before and after the filter."),
        c("qc_flowcell_position*.jpg", "Figure", "Flow-cell maps of cells per tile, guide assignment, median counts and median area."),
        c("qc_segmentation_by_well.jpg", "Figure", "Segmentation QC (anucleate, very small or very large cells) per well."),
        c("qc_summary.csv", "Table (CSV)", "One row per well: tiles, cells, retained, medians of area, nuclear area, assigned counts and fraction."),
        c("qc_filter_cascade.csv", "Table (CSV)", "Cells removed and retained by each filter in turn."),
        c("qc_well_flags.csv", "Table (CSV)", "Robust z scores of every well metric (outlier wells)."),
        c("seg_qc_by_well.csv", "Table (CSV)", "Anucleate %, cells under 50 / over 3000 um2, median areas per well."))),
      tc_man_results("qc"),
      tc_man_time("qc")),

    davis_man_sec("Cytoprofiling Analysis > Normalization", icon_name = "sliders",
      tc_man_shot("Normalization_menu.png", "Normalization menu"),
      P("Normalizes each assay: counts by batch totals and well median-of-ratios, protein and phospho optionally by CLR, cell painting features scaled."),
      davis_man_input("the QC-filtered cells (raw counts of RNA, protein, phospho and the cell painting features)."),
      tc_man_rows("norm", list(
        c("Assays to normalize", "RNA, protein, phospho and cell painting."),
        c("Method", "Batch total then well median-of-ratios (default) or alternatives."),
        c("Use CLR for protein and phospho regardless", "Centred log-ratio for antibody targets."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("norm_depth*.jpg", "Figure", "Counts per cell before and after normalization, per assay."),
        c("norm_mean_variance*.jpg", "Figure", "Mean-variance relationship of each assay."),
        c("norm_cell_factors.jpg, norm_well_factors.jpg", "Figure", "Cell and well size factors."),
        c("norm_summary.csv", "Table (CSV)", "One row per assay: targets, method, median counts and targets detected per cell, factor spread and well-factor range."))),
      tc_man_results("norm"),
      tc_man_time("norm")),

    davis_man_sec("Cytoprofiling Analysis > Clustering and UMAP", icon_name = "braille",
      tc_man_shot("Clustering_and_UMAP_menu.png", "Clustering and UMAP menu"),
      P("Joint embedding of the assays (PCA, optional Harmony by well), Leiden/Louvain clustering with a resolution sweep, and UMAP."),
      davis_man_input("the normalized assays chosen for the distance metric."),
      tc_man_rows("cluster", list(
        c("Assays in the distance metric", "Assays combined in the embedding."),
        c("Clustering method", "Leiden (default), Louvain or k-means."),
        c("Leiden resolution", "Higher = more clusters."),
        c("Components", "Principal components used."),
        c("Neighbours (k)", "Neighbours of the graph."),
        c("UMAP min_dist", "UMAP spread."),
        c("Correct the embedding for well (Harmony)", "Remove well effects."),
        c("Seed", "Random seed."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("umap_overview.jpg, embedding_*.jpg", "Figure", "UMAP coloured by cluster, condition, well, counts and cell area."),
        c("cluster_composition*.jpg", "Figure", "Cluster composition by condition and by well."),
        c("resolution_sweep.jpg, pca_elbow.jpg, cluster_quality.jpg", "Figure", "Clusters and modularity per resolution, PCA variance and cluster quality."),
        c("cluster_by_condition.csv", "Table (CSV)", "Per cluster and condition: cells, % of cluster, % of condition and the spread between wells."),
        c("cluster_centroids.csv", "Table (CSV)", "UMAP centre and cells of each cluster."),
        c("cluster_diagnostics.csv", "Table (CSV)", "Per cluster: cells, wells, top well and condition, evenness, median counts and area."),
        c("clustering_resolution_sweep.csv", "Table (CSV)", "Resolution, clusters, modularity and small clusters; the chosen resolution."))),
      tc_man_results("cluster"),
      tc_man_time("cluster")),

    davis_man_sec("Cytoprofiling Analysis > Cell Annotation", icon_name = "tags",
      tc_man_shot("Cell_Annotation_menu.png", "Cell Annotation menu"),
      P("Proposes cell states from marker modules of the panel (UCell scores), with the margin to the runner-up label and the cell cycle phase."),
      davis_man_input("the clusters (or cells) and the curated signalling / identity modules carried by the panel."),
      tc_man_rows("annot", list(
        c("Scoring", "UCell (rank-based) or mean z-score."),
        c("Annotate", "Clusters or single cells."),
        c("Members the panel must carry", "Minimum module genes measured on the panel."),
        c("Min cells per group", "Smallest group annotated."),
        c("Also call cell cycle phase", "G1/S/G2M phase calls."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("annot_map.jpg", "Figure", "The embedding coloured by the proposed state."),
        c("annot_modules.jpg", "Figure", "Module scores of each group (which module each group takes)."),
        c("annot_margins.jpg", "Figure", "Margin to the runner-up module: how well each group is characterised."),
        c("annot_phase.jpg, annot_composition.jpg", "Figure", "Cell cycle phase and state composition by condition."),
        c("annot_assignments.csv", "Table (CSV)", "Per group: cells, label, module, z score, margin, runner-up, members carried and the call."),
        c("annot_composition_table.csv", "Table (CSV)", "Per group and label: wells, cells, % and SD between wells."),
        c("annot_module_support.csv", "Table (CSV)", "Per module: members carried by the panel, declared and not measured."))),
      tc_man_results("annot"),
      tc_man_time("annot")),

    davis_man_sec("Cytoprofiling Analysis > Markers and DE", icon_name = "chart-line",
      tc_man_shot("Markers_and_DE_menu.png", "Markers and DE menu"),
      P("Markers of every cluster or annotated state across all assays (rank-sum per cell or well-level pseudobulk), and scores of signalling modules."),
      davis_man_input("the clusters or annotated states and every assay of the panel."),
      tc_man_rows("markers", list(
        c("Compare", "Clusters or states."),
        c("Targets from", "Assays tested."),
        c("Test", "Per cell (rank-sum) or per well (pseudobulk)."),
        c("Min cells per group", "Smallest group tested."),
        c("Module sets", "Signalling module definitions."),
        c("Per-cell score", "UCell or mean."),
        c("Adjusted p cut-off", "Marker FDR."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("markers_panel_Heatmap.jpg, _Dot_plot.jpg, _Ranked_AUC.jpg", "Figure", "Top markers of every group in the chosen view."),
        c("markers_volcano_&lt;group&gt;.jpg", "Figure", "Effect against significance for each group against the rest."),
        c("markers_target_umap.jpg, markers_target_violin.jpg", "Figure", "One target on the embedding and by group."),
        c("modules_enrichment.jpg, modules_score_umap_*.jpg", "Figure", "Module enrichment per group and every module score on the embedding."),
        c("markers_rna.csv, markers_protein.csv, markers_phospho.csv, markers_cellpaint.csv", "Table (CSV)", "Per group and feature: AUC, delta, means, % above median, cells, p, wells, well delta and adjusted p."),
        c("marker_statistics.csv", "Table (CSV)", "All assays together: group, assay, target, AUC, delta, cells, wells and adjusted p."),
        c("module_enrichment.csv, module_scores.csv", "Table (CSV)", "Module shift per group (p, adjusted p) and module scores per group (mean, SD across cells and wells)."))),
      tc_man_results("markers"),
      tc_man_time("markers")),

    davis_man_sec("Cytoprofiling Analysis > Gene Plots", icon_name = "chart-area",
      tc_man_shot("Gene_Plots_menu.png", "Gene Plots menu"),
      P("Dot, violin, ridge, heatmap and feature plots of any targets by cluster, state or condition; panel profile and target correlation."),
      davis_man_input("any targets of the panel (or the top markers) and a grouping (cluster, state or condition)."),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("feature_view_*.jpg", "Figure", "Dot plot, violins, ridges, heatmap, feature plots on the embedding, abundance, panel profile and target correlation."),
        c("dotplot_data.csv, dotplot_data_by_condition.csv", "Table (CSV)", "Per target and cluster (and condition): cells, mean and fraction above the target median."),
        c("group_means_by_cluster*.csv", "Table (CSV)", "Mean and mean z of each target per cluster (and condition)."),
        c("feature_view_targets.csv, multimodal_profile.csv", "Table (CSV)", "Targets drawn (rank, AUC, delta, adjusted p) and the mean profile of every target per cluster."))),
      tc_man_results("views")),

    davis_man_sec("Cytoprofiling Analysis > Condition Comparison", icon_name = "scale-balanced",
      tc_man_shot("Condition_Comparison_menu.png", "Condition Comparison menu"),
      P("Well-level differential analysis between conditions for every assay (wells are the replicates), composition shifts of the clusters and, optionally, morphology."),
      davis_man_input("the design of Data Upload (wells as replicates): well-level pseudobulk of every assay; cluster composition and morphology when chosen."),
      tc_man_rows("de", list(
        c("Compare wells by", "Design column."),
        c("Baseline", "Reference level."),
        c("Compared with", "Tested level."),
        c("Assays", "Assays tested."),
        c("Also test morphology (well medians)", "Cell painting morphology features."),
        c("Depth correction (count assays)", "Median of ratios."),
        c("Shrink fold changes", "Empirical-Bayes shrinkage."),
        c("Min cells per well", "Wells with fewer cells are skipped."),
        c("FDR", "Significance threshold."),
        c("log2 fold-change floor", "Minimum effect."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("volcano.jpg", "Figure", "log2 fold change against -log10 FDR, every assay."),
        c("composition_shifts.jpg", "Figure", "Change of each cluster share between the conditions."),
        c("de_top_targets_by_well.jpg, de_target_by_well.jpg", "Figure", "Top targets well by well."),
        c("de_morphology.jpg, de_fold_change_vs_abundance.jpg, de_well_depth.jpg", "Figure", "Morphology differences, fold change against abundance and well depth."),
        c("de_statistics.csv, de_rna.csv, de_protein.csv, de_phospho.csv, de_cellpaint.csv", "Table (CSV)", "Per feature: base mean, log2FC, SE, statistic, P, FDR and whether it passes the fold-change floor."),
        c("de_Group_WT_vs_LPP.csv", "Table (CSV)", "The same for the named contrast."),
        c("composition_shifts.csv", "Table (CSV)", "Per cluster: cells, fraction in each group, log2FC, P and FDR."),
        c("de_morphology_statistics.csv, de_top_targets_by_well_values.csv, well_design.csv", "Table (CSV)", "Morphology tests (well medians), the per-well values of the top targets and the well design used."))),
      tc_man_results("de"),
      tc_man_time("de")),

    davis_man_sec("Cytoprofiling Analysis > Phospho Signaling", icon_name = "bolt",
      tc_man_shot("Phospho_Signaling_menu.png", "Phospho Signaling menu"),
      P("Phospho/total activity ratios and nuclear/cytoplasmic translocation compared between conditions."),
      davis_man_input("phospho and total protein targets of the panel, paired by protein and site, and the condition design."),
      tc_man_rows("phospho", list(
        c("Readout", "Activity (phospho/total) or translocation."),
        c("Pairs to include", "Exact or partial phospho-total pairs."),
        c("FDR", "Significance threshold."),
        c("log2 ratio-change floor", "Minimum effect."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("phospho_activity.jpg, phospho_effect_sizes.jpg", "Figure", "Activity (phospho / total) change of every pair and the effect sizes."),
        c("phospho_by_cluster.jpg, phospho_pair_by_well.jpg, phospho_translocation.jpg", "Figure", "Activity per cluster, one pair well by well, and nuclear / cytoplasmic translocation."),
        c("phospho_activity_&lt;contrast&gt;.csv, phospho_contrasts.csv", "Table (CSV)", "Per pair: base mean, log2FC of the ratio, SE, P, FDR, protein, site, match and the ratios of both groups."),
        c("phospho_pairs.csv, phospho_ratios.csv", "Table (CSV)", "The phospho-total pairs used, and the log ratio of every pair per well."))),
      tc_man_results("phospho"),
      tc_man_time("phospho")),

    davis_man_sec("Spatial Analysis > Spatial Images", icon_name = "image",
      tc_man_shot("Spatial_Images_menu.png", "Spatial Images - imaging field"),
      tc_man_shot("Spatial_Images2_menu.png", "Spatial Images - cell gallery"),
      P("Cell painting images of an imaging field with the segmented cells coloured by cluster, and galleries of typical cells per group."),
      davis_man_input("the cell painting images of the run (downloaded with the example) and the segmentation masks; any grouping."),
      tc_man_rows("images", list(
        c("Imaging field", "Field (well, tile) shown."),
        c("Stains", "Cell painting channels."),
        c("Colour the cells by", "Cluster, state or target."),
        c("Cells drawn as", "Outlines or filled."),
        c("Cells per group", "Cells in the gallery."),
        c("Window (um)", "Crop around each cell."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("cell_image_field.jpg", "Figure", "One imaging field with the cells coloured by the chosen grouping."),
        c("cell_gallery.jpg", "Figure", "Typical cells of every group."),
        c("groups_cells_by_gene.jpg", "Figure", "Cells of each group shown with their target expression."),
        c("imaged_fields.csv", "Table (CSV)", "Per field: well, tile, condition, cells, kept and the image-mask match checks."),
        c("groups_summary.csv", "Table (CSV)", "Per cluster: cells, kept by QC, kept on images, wells, fields and % of the run."))),
      tc_man_results("images"),
      tc_man_time("images")),

    davis_man_sec("Spatial Analysis > Spatial Statistics", icon_name = "map",
      tc_man_shot("Spatial_Statistics_menu.png", "Spatial Statistics - neighbourhood"),
      tc_man_shot("Spatial_Statistics2_menu.png", "Spatial Statistics - autocorrelation"),
      P("Neighbourhood enrichment of cluster labels (permutations), Ripley's L, cell density and spatial autocorrelation (Moran's I or Geary's C) of features."),
      davis_man_input("the cell centroids within each imaging field and the cluster labels; features for the autocorrelation."),
      tc_man_rows("spatial", list(
        c("Neighbours per cell (k)", "Neighbours of each cell."),
        c("Label permutations", "Permutations of the enrichment test."),
        c("Min labelled cells per cluster", "Smallest cluster tested."),
        c("FDR threshold", "Significance threshold."),
        c("Density bandwidth (um)", "Kernel bandwidth of the density map."),
        c("Which features", "Features tested for autocorrelation."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("spatial_map.jpg, spatial_field.jpg", "Figure", "Clusters at their positions (whole run and one field)."),
        c("spatial_enrichment.jpg", "Figure", "Neighbourhood enrichment of every pair of clusters (z score)."),
        c("spatial_ripley_L.jpg, spatial_density.jpg", "Figure", "Ripley's L(r) - r and the cell density."),
        c("spatial_autocorrelation.jpg, spatial_features_one_field.jpg", "Figure", "Moran's I / Geary's C of the features and one feature on one field."),
        c("spatial_enrichment.csv", "Table (CSV)", "Per pair of clusters: contacts, expected, z, P and FDR."),
        c("spatial_ripley.csv", "Table (CSV)", "r, L(r) - r and its SE."),
        c("spatial_autocorrelation.csv, spatial_autocorrelation_summary.csv", "Table (CSV)", "Per well and feature: Moran's I, Geary's C, z, P, FDR, detrended I; the summary across wells."),
        c("spatial_fields.csv", "Table (CSV)", "Per field: well, group, lane, position, cells, labelled cells and density."))),
      tc_man_results("spatial"),
      tc_man_time("spatial", "neighbourhood tests and autocorrelation")),

    davis_man_sec("Spatial Analysis > Morphology", icon_name = "shapes",
      tc_man_shot("Morphology_menu.png", "Morphology menu"),
      P("CellProfiler-style morphology features: PCA space, separation of groups (PERMANOVA) and the features that differ."),
      davis_man_input("the cell painting (CellProfiler-style) morphology features of the QC-filtered cells."),
      tc_man_rows("morph", list(
        c("Components kept", "PCs of the morphology space."),
        c("PERMANOVA permutations", "Permutations of the separation test."),
        c("Compare", "Groups compared."),
        c("Families", "Feature families used."),
        c("FDR threshold", "Significance threshold."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("morph_space.jpg, morph_umap_by_cluster.jpg, morph_umap_by_condition.jpg", "Figure", "Cells in the morphology PCA / UMAP space."),
        c("morph_separation.jpg, morph_features.jpg, morph_feature_one.jpg", "Figure", "PERMANOVA separation of the groups, top features per group and one feature."),
        c("morph_composition.jpg, morph_family_stain_map.jpg", "Figure", "Feature families and stains used."),
        c("morph_feature_tests.csv", "Table (CSV)", "Per group and feature: family, stain, AUC, difference, means, cells, P and FDR."),
        c("morph_space_coordinates.csv", "Table (CSV)", "Per cell: well, condition, cluster, PC1-PC5 and UMAP coordinates."),
        c("morph_inventory.csv, morph_composition.csv, morph_family_stain.csv", "Table (CSV)", "Every feature (family, stain, missing, median, MAD) and the family / stain summaries."))),
      tc_man_results("morph"),
      tc_man_time("morph")),

    davis_man_sec("Advanced Analysis > Batch Comparisons", icon_name = "layer-group",
      tc_man_shot("Batch_Comparisons_menu.png", "Batch Comparisons menu"),
      P("Runs every contrast of the design at once (differential analysis, phospho activity, composition, DE within clusters, modules, morphology) with a pseudobulk overview."),
      davis_man_input("the design table with every contrast (or a contrast table you upload); the assays, clusters, modules and morphology."),
      tc_man_rows("compare", list(
        c("Compare levels of", "Design column."),
        c("Reference level", "Baseline."),
        c("Analyses per contrast", "Analyses run for every contrast."),
        c("FDR threshold", "Significance threshold."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("00_all_comparisons/de_overview.jpg, pseudobulk_pca.jpg", "Figure", "Significant features per contrast and the PCA of the well pseudobulks."),
        c("&lt;nn&gt;_&lt;contrast&gt;/volcano_*.jpg, composition_*.jpg", "Figure", "Volcano and composition of each contrast (one folder per contrast)."),
        c("00_all_comparisons/*.csv", "Table (CSV)", "Contrasts, overview, DE / composition / per-cluster summaries, module scores and pseudobulk matrices by well."),
        c("&lt;nn&gt;_&lt;contrast&gt;/de_*.csv, composition_*.csv, modules_*.csv, morphology_*.csv, phospho_activity_*.csv", "Table (CSV)", "The full results of each contrast (same columns as Condition Comparison)."))),
      tc_man_results("compare"),
      tc_man_time("compare")),

    davis_man_sec("Advanced Analysis > Integrative Analysis", icon_name = "diagram-project",
      tc_man_shot("Integrative_Analysis_menu.png", "Integrative Analysis menu"),
      P("How much of each assay's variation is explained by cluster, condition and well; cross-modal concordance (RNA vs protein) and residuals."),
      davis_man_input("the clusters, the conditions and every assay of the panel."),
      tc_man_rows("integrative", list(
        c("Group by", "Grouping of the decomposition."),
        c("Compare against", "Second factor."),
        c("Assays in the decomposition", "Assays analysed."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("integrative_variance.jpg", "Figure", "Share of each assay's variation explained by cluster, condition and well."),
        c("integrative_cross_modal.jpg, integrative_concordance.jpg", "Figure", "RNA / protein / phospho against morphology correlations, and the concordance of signalling and morphology clusters."),
        c("integrative_residuals.jpg, integrative_composition_slope.jpg", "Figure", "Groups over- or under-represented beyond expectation."),
        c("integrative_variance_shares.csv", "Table (CSV)", "Per block and feature: variance shares of cluster, condition and well."),
        c("integrative_cross_modal_all.csv, integrative_cross_modal_pairs.csv", "Table (CSV)", "Cross-modal Spearman rho, P and FDR."),
        c("integrative_concordance_crosstab.csv, integrative_residuals.csv", "Table (CSV)", "Cluster cross-tabulation and residuals per group."))),
      tc_man_results("integrative"),
      tc_man_time("integrative")),

    davis_man_sec("Advanced Analysis > Trajectory and Pseudotime Analysis", icon_name = "route",
      tc_man_shot("Trajectory_menu.png", "1. Learn trajectory"),
      tc_man_shot("Trajectory2_menu.png", "2. Order cells in pseudotime"),
      tc_man_shot("Trajectory3_menu.png", "3. Find genes that change along the pseudotime"),
      tc_man_shot("Trajectory4_menu.png", "4. Plot genes along the pseudotime"),
      P("Monocle 3 trajectory in four steps: 1. learn the trajectory graph on the UMAP (use_partition, close_loop, neighbours, maximum graph nodes); 2. order the cells in pseudotime from a root cluster; 3. find the targets that change along the pseudotime (graph test, Moran's I); 4. plot the top or your own targets along the pseudotime, on the UMAP and in the imaged field."),
      davis_man_input("the UMAP of Clustering and UMAP with the clusters (or states) as groups (Monocle 3); the targets of the chosen assay for steps 3 and 4."),
      tc_man_rows("traj", list(
        c("Select the cell type method", "Clusters or annotated states used as groups and root choices."),
        c("Assay whose targets are tested (steps 3 and 4)", "RNA, protein or phospho targets tested along pseudotime."),
        c("use_partition", "Learn one graph per partition of the UMAP."),
        c("close_loop", "Allow closed loops in the graph."),
        c("Maximum principal graph nodes (0 = automatic)", "Lower it (for example 150) if memory runs out."),
        c("Root group (start of the trajectory)", "Where the pseudotime starts (step 2)."),
        c("neighbor_graph", "Principal graph or KNN for graph_test (step 3: Moran's I of each target along the trajectory)."),
        c("No. of genes to display", "Top changing targets plotted (step 4)."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("trajectory_plot.jpg", "Figure", "The principal graph on the UMAP with branch points, roots and leaves."),
        c("trajectory_cells_in_pseudotime.jpg, trajectory_pseudotime_umap.jpg", "Figure", "Cells coloured by pseudotime."),
        c("trajectory_pseudotime_by_group.jpg, trajectory_pseudotime_spatial.jpg", "Figure", "Pseudotime per group and at the cell positions."),
        c("trajectory_top_genes_umap.jpg, _spatial.jpg, _trend.jpg", "Figure", "Top changing targets on the UMAP, at the cell positions and along pseudotime."),
        c("trajectory_pseudotime_per_cell.csv", "Table (CSV)", "Per cell: pseudotime (scaled and raw), reachable, partition, root, cluster and sample."),
        c("trajectory_genes.csv", "Table (CSV)", "Per target: Moran's I, statistic, P, q value, status and the neighbour graph used."))),
      tc_man_results("traj"),
      tc_man_time("traj", with(as.list(TC_MANUAL_RUN$traj_steps), sprintf("learn %s, order %s, find genes %s", tc_man_secs(learn), tc_man_secs(order), tc_man_secs(genes))))),

    davis_man_sec("Advanced Analysis > GO Enrichment", icon_name = "sitemap",
      tc_man_shot("GO_Enrichment_menu.png", "GO Enrichment menu"),
      P("GO over-representation of the genes of a result: cluster markers (one cluster against the rest; several clusters can be selected) by default, or a differential analysis. Ontology BP, MF, CC or ALL."),
      davis_man_input("a result of the app: cluster markers (one cluster against the rest) or a differential analysis; targets mapped to genes."),
      tc_man_rows("go", list(
        c("Test the result of", "Cluster markers (default) or a differential analysis."),
        c("Genes from", "RNA, or protein targets as genes."),
        c("Species of the panel", "Human or mouse."),
        c("Ontology", "Biological process, molecular function, cellular component or ALL."),
        c("Genes to test", "Up, down or both directions."),
        c("Gene FDR at most", "Genes entering the test."),
        c("Smallest set (measured genes)", "Smallest GO term (3 by default)."),
        c("Term FDR at most", "Terms reported."),
        c("Terms in the figures", "Terms plotted."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("go_&lt;style&gt;.jpg", "Figure", "Dot / bubble, bar, lollipop, enrichment map, gene-concept networks, heatmap, UpSet, tree, GO hierarchy and term-gene boxplot."),
        c("go_terms.csv", "Table (CSV)", "Per term: ID, term, genes, GeneRatio, BgRatio, FoldEnrichment, P, FDR and gene list."),
        c("go_genes.csv, go_gene_mapping.csv", "Table (CSV)", "Targets tested (log2FC, P, FDR) and how each target was mapped to a gene."))),
      tc_man_results("go"),
      tc_man_time("go", "differential analysis WT vs LPP; one cluster takes about 5 s")),

    davis_man_sec("Advanced Analysis > GSEA", icon_name = "ranking-star",
      tc_man_shot("GSEA_menu.png", "GSEA menu"),
      P("Ranked gene set enrichment of a result against KEGG, Reactome, Hallmark or GO collections."),
      davis_man_input("a result of the app with all targets ranked (signed statistic or fold change); targets mapped to genes."),
      tc_man_rows("gsea", list(
        c("Test the result of", "Cluster markers (default) or a differential analysis."),
        c("Gene sets", "Collection."),
        c("Rank genes by", "Signed test statistic or fold change."),
        c("Smallest set (measured genes)", "Smallest set tested."),
        c("Term FDR at most", "Sets reported."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("gsea_&lt;style&gt;.jpg", "Figure", "Dot / bubble, NES bar, lollipop, networks, heatmap, UpSet, tree, leading-edge boxplot, ridge, running score and GSEA table."),
        c("gsea_terms.csv", "Table (CSV)", "Per gene set: ID, term, set size, ES, NES, P, FDR, leading edge and core genes."),
        c("gsea_genes.csv, gsea_gene_mapping.csv", "Table (CSV)", "Ranked targets and their gene mapping."))),
      tc_man_results("gsea"),
      tc_man_time("gsea")),

    davis_man_sec("Advanced Analysis > Pathway Analysis", icon_name = "diagram-project",
      tc_man_shot("Pathway_Analysis_menu.png", "Pathway Analysis menu"),
      P("Pathway over-representation (KEGG, Reactome, WikiPathways from MSigDB) of the genes of a result."),
      davis_man_input("a result of the app (cluster markers or a differential analysis); targets mapped to genes."),
      tc_man_rows("kegg", list(
        c("Test the result of", "Cluster markers (default) or a differential analysis."),
        c("Pathway collection", "KEGG, Reactome or WikiPathways."),
        c("Genes to test", "Up, down or both."),
        c("Smallest set (measured genes)", "Smallest pathway (3 by default)."),
        c("Term FDR at most", "Pathways reported."))),
      davis_man_h("Output files"),
      davis_man_files(list(
        c("kegg_&lt;style&gt;.jpg", "Figure", "Dot / bubble, bar, lollipop, networks, heatmap, UpSet, tree and term-gene boxplot."),
        c("kegg_terms.csv", "Table (CSV)", "Per pathway: ID, term, genes, GeneRatio, BgRatio, FoldEnrichment, P, FDR and gene list."),
        c("kegg_genes.csv, kegg_gene_mapping.csv", "Table (CSV)", "Targets tested and their gene mapping."))),
      tc_man_results("kegg"),
      tc_man_time("kegg")),

    davis_man_sec("Run Log and Bulk Downloads", icon_name = "file-zipper",
      tc_man_shot("Run_log_menu.png", "Run Log"),
      tc_man_shot("Bulk_Downloads_menu.png", "Bulk Downloads"),
      P("The Run Log records every action with its parameters and duration (run_actions.csv); Bulk Downloads exports every figure and table in one folder per menu, with the run report and session information."))
  )
}

tc_manual_ui <- function() {
  t <- TC_MANUAL_RUN$times
  lab <- CD_TAB_LABELS[intersect(names(CD_TAB_LABELS), names(t))]
  rows <- lapply(names(lab), function(k) c(lab[[k]], tc_man_secs(t[[k]]), ""))
  rows[[length(rows) + 1L]] <- c("<b>All steps</b>", paste0("<b>", tc_man_secs(sum(t)), "</b>"), "")
  davis_man_page("TetonFlow",
    intro = "RNA, protein, phospho and cell painting of every cell, analysed per cell and per well.",
    tabs = list("Teton Cytoprofiling" = tagList(
      fluidRow(box(width = 12, status = "info", solidHeader = TRUE, title = "Reference run",
        davis_man_p(HTML(paste("<b>Data:</b> built-in example <b>HeLa, untreated vs lambda phosphatase</b> (Element public run",
          "ACE-3376): 21,273 cells, 338 RNA targets, 25 protein and 25 phospho targets and 6 cell painting stains, all cells loaded."))),
        davis_man_p("Run on 4 November 2026 (export folder Results/TetonFlow_export). The 'Reference run' values are the settings of this run, read from its Run Log; the figures are from its Bulk Downloads export."),
        davis_man_p("Each page below lists its Input (what it works on), its controls with the reference value, and its Output files with their format and contents."),
        davis_man_tip("Work through the menus in order: a page stays locked (greyed, with a lock) until the step it needs has finished."),
        tags$details(style = "margin-top:8px",
          tags$summary(style = "cursor:pointer; font-weight:600", "Approximate time of every step"),
          davis_man_runtime(rows, head = c("Step", "Reference run", ""))))),
      fluidRow(tc_man_sections()))))
}
