# =====================================================================
# Oasis_Make_Maps.R
# Builds the four detection maps (2019, 2019-2020, 2022, 2023) from the
# GeoPackage produced by Oasis_Classify_Composites_and_Export.R.
# One figure per timeframe: Simone Pond (left) + Thousand Palms Oasis (right),
# satellite basemap, colour-coded by Map_Class, primer sets in the caption.
# Run the whole script (Cmd+Shift+Return in RStudio).
# =====================================================================

# ----------------------------- SETTINGS ------------------------------
gpkg    <- "~/Desktop/Oasis_Maps/Oasis_detection_maps.gpkg"
out_dir <- "~/Desktop/Oasis_Maps/figures"
BASEMAP <- "Esri.WorldImagery"   # satellite; set to NULL for a plain background
ZOOM    <- 19                    # tile zoom (18 = coarser, 20 = finer)
FIG_W   <- 10; FIG_H <- 6; DPI <- 300

timeframes <- c("2019"      = "2019",
                "2019-2020" = "2019_2020",   # layer-name suffix in the gpkg
                "2022"      = "2022",
                "2023"      = "2023")
ponds <- c("Simone Pond", "TPO")
pond_titles <- c("Simone Pond" = "Simone Pond", "TPO" = "Thousand Palms Oasis")

classes <- c("Native", "Naturalized", "Invasive", "Endangered")
# Okabe-Ito colorblind-safe palette (bluish green, sky blue, vermillion, yellow)
cols    <- c(Native = "#009E73", Naturalized = "#56B4E9",
             Invasive = "#D55E00", Endangered = "#F0E442")
shapes  <- c(Native = 21, Naturalized = 22, Invasive = 24, Endangered = 23)
sizes   <- c(Native = 3.2, Naturalized = 3.4, Invasive = 4.2, Endangered = 5)

# Footnotes added to a map's caption (names = timeframe). Edit freely.
FOOTNOTES <- c("2019" = paste0("Two further invasive species detected in 2019 fell below the 10-read threshold and are not mapped: ",
                               "Lolium perenne (7 reads, 1 sample) and Xiphophorus hellerii (8 reads, 3 samples). ",
                               "CO1 and vert12S were not run in 2019."))

# --------------------------- PACKAGES --------------------------------
pkgs <- c("sf", "dplyr", "ggplot2", "tidyterra", "maptiles", "terra",
          "ggspatial", "patchwork", "writexl")
new <- setdiff(pkgs, rownames(installed.packages()))
if (length(new)) install.packages(new)
suppressPackageStartupMessages(invisible(lapply(pkgs, library, character.only = TRUE)))

gpkg    <- path.expand(gpkg)
out_dir <- path.expand(out_dir)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
if (!file.exists(gpkg)) stop("GeoPackage not found: ", gpkg)

# --------------------------- READ DATA -------------------------------
read_tf <- function(suffix) {
  x <- st_read(gpkg, layer = paste0("detections_offset_", suffix), quiet = TRUE)
  x <- st_transform(x, 4326)
  x$Map_Class <- factor(x$Map_Class, levels = classes)   # drawing order: rare classes on top
  x[order(x$Map_Class), ]
}
dets <- lapply(timeframes, read_tf)
names(dets) <- names(timeframes)

cov <- st_read(gpkg, layer = "marker_coverage", quiet = TRUE)
cov <- as.data.frame(cov)

# ---------------- fixed map window per pond (same on all 4 maps) -----
pond_window <- function(p) {
  pts <- do.call(rbind, lapply(dets, function(d) d[d$Pond == p, "geom"]))
  bb  <- st_bbox(pts)
  lat0 <- mean(c(bb["ymin"], bb["ymax"])); lon0 <- mean(c(bb["xmin"], bb["xmax"]))
  k    <- cos(lat0 * pi / 180)
  half <- max(bb["ymax"] - bb["ymin"], (bb["xmax"] - bb["xmin"]) * k) * 0.65 + 0.0003
  st_bbox(c(xmin = lon0 - half / k, xmax = lon0 + half / k,
            ymin = lat0 - half,     ymax = lat0 + half), crs = st_crs(4326))
}
windows <- lapply(ponds, pond_window); names(windows) <- ponds

get_base <- function(bb) {
  if (is.null(BASEMAP)) return(NULL)
  tryCatch({
    r <- get_tiles(st_as_sfc(bb), provider = BASEMAP, zoom = ZOOM, crop = TRUE,
                   project = FALSE, verbose = FALSE)
    terra::project(r, "EPSG:4326")
  }, error = function(e) {
    message("Basemap download failed (", conditionMessage(e), "); using plain background.")
    NULL
  })
}
basemaps <- lapply(windows, get_base)

# ----------------------------- MAPPING -------------------------------
make_panel <- function(d, p, show_scale) {
  bb <- windows[[p]]
  g  <- ggplot()
  if (!is.null(basemaps[[p]])) g <- g + geom_spatraster_rgb(data = basemaps[[p]], maxcell = 5e6)
  g <- g +
    geom_sf(data = d[d$Pond == p, ],
            aes(fill = Map_Class, shape = Map_Class, size = Map_Class),
            colour = "black", stroke = 0.5, alpha = 0.95) +
    coord_sf(xlim = c(bb["xmin"], bb["xmax"]), ylim = c(bb["ymin"], bb["ymax"]),
             crs = 4326, expand = FALSE) +
    scale_x_continuous(n.breaks = 3) +
    labs(title = pond_titles[[p]]) +
    theme_minimal(base_size = 11) +
    theme(plot.title = element_text(face = "bold", size = 12),
          axis.text = element_text(size = 7), axis.title = element_blank(),
          panel.grid = element_line(colour = "white", linewidth = 0.15))
  if (show_scale) {
    g <- g + annotation_scale(location = "bl", width_hint = 0.3, text_col = "white",
                              line_col = "white", bar_cols = c("white", "grey20"))
  }
  g + annotation_north_arrow(location = "tr", which_north = "true",
                             height = unit(0.8, "cm"), width = unit(0.8, "cm"),
                             style = north_arrow_minimal(text_col = "white", line_col = "white",
                                                         fill = "white"))
}

make_map <- function(tf) {
  d <- dets[[tf]]
  # number of distinct species per class (for legend labels)
  n_sp <- tapply(d$SOI_Name, d$Map_Class, function(v) length(unique(v)))
  n_sp[is.na(n_sp)] <- 0
  labs_cls <- setNames(paste0(classes, " (", n_sp[classes], " spp.)"), classes)
  n_samp <- length(unique(d$SampleID))

  # primer sets actually run for this timeframe
  cv <- cov[cov$Timeframe == tf, ]
  run_m  <- sub("_.*$", "", cv$Marker[cv$Run == "Yes"])
  none_m <- sub("_.*$", "", cv$Marker[cv$Run != "Yes"])
  cap <- paste0("Primer sets run: ", paste(run_m, collapse = ", "),
                if (length(none_m)) paste0("  |  Not run: ", paste(none_m, collapse = ", ")) else "",
                "\nFilters: species-level matches; at least 10 reads per sample/marker; ",
                "native species documented in the Coachella Valley region only; ",
                "samples with unreliable coordinates excluded.",
                if (tf %in% names(FOOTNOTES)) paste0("\n", FOOTNOTES[[tf]]) else "",
                if (!is.null(BASEMAP)) "\nImagery \u00a9 Esri, Maxar, Earthstar Geographics." else "")

  p1 <- make_panel(d, ponds[1], TRUE)
  p2 <- make_panel(d, ponds[2], FALSE)

  (p1 + p2) +
    plot_layout(guides = "collect") +
    plot_annotation(
      title    = paste0("eDNA detections, ", tf),
      subtitle = paste0(n_samp, " samples with mapped detections"),
      caption  = cap,
      theme = theme(plot.title = element_text(face = "bold", size = 15),
                    plot.caption = element_text(size = 7.5, hjust = 0, colour = "grey25"))) &
    scale_fill_manual(name = "Classification", values = cols, labels = labs_cls, drop = FALSE) &
    scale_shape_manual(name = "Classification", values = shapes, labels = labs_cls, drop = FALSE) &
    scale_size_manual(name = "Classification", values = sizes, labels = labs_cls, drop = FALSE) &
    guides(fill  = guide_legend(override.aes = list(shape  = unname(shapes[classes]),
                                                  size   = unname(sizes[classes]) + 0.5,
                                                  colour = "black")),
           shape = "none", size = "none")
}

for (tf in names(timeframes)) {
  message("Building map: ", tf)
  fig <- make_map(tf)
  base <- file.path(out_dir, paste0("Oasis_map_", tf))
  ggsave(paste0(base, ".png"), fig, width = FIG_W, height = FIG_H, dpi = DPI, bg = "white")
  ggsave(paste0(base, ".pdf"), fig, width = FIG_W, height = FIG_H, bg = "white")
}
message("Done. Figures saved in: ", out_dir)


# =====================================================================
# SUPPLEMENTARY TABLE: every mapped species with its classification
# One sheet per timeframe + an all-years presence table + notes + primer sets
# =====================================================================
split_mk <- function(x) paste(sort(unique(unlist(strsplit(x, ",\\s*")))), collapse = ", ")
blank_na <- function(df) { df[] <- lapply(df, function(v) if (is.character(v)) ifelse(is.na(v), "", v) else v); df }

supp <- lapply(names(dets), function(tf) {
  d <- st_drop_geometry(dets[[tf]])
  d$Map_Class <- as.character(d$Map_Class)
  out <- d %>%
    group_by(Species = SOI_Name, Classification = Map_Class) %>%
    summarise(Threat_Status        = first(Threat_Status),
              Subspecies_Flag      = first(Subspecies_Flag),
              Native_Range         = first(Native_Range),
              Markers_detected     = split_mk(Markers),
              Samples              = n_distinct(SampleID),
              Samples_Simone_Pond  = n_distinct(SampleID[Pond == "Simone Pond"]),
              Samples_TPO          = n_distinct(SampleID[Pond == "TPO"]),
              Total_reads          = sum(Reads),
              .groups = "drop") %>%
    mutate(Classification = factor(Classification, levels = classes)) %>%
    arrange(Classification, Species) %>%
    mutate(Classification = as.character(Classification))
  blank_na(as.data.frame(out))
})
names(supp) <- names(dets)

sp_all <- unique(do.call(rbind, lapply(supp, function(x)
  x[, c("Species", "Classification", "Threat_Status", "Subspecies_Flag", "Native_Range")])))
for (tf in names(supp)) sp_all[[paste0("Detected_", tf)]] <- ifelse(sp_all$Species %in% supp[[tf]]$Species, "X", "")
sp_all$Classification <- factor(sp_all$Classification, levels = classes)
sp_all <- sp_all[order(sp_all$Classification, sp_all$Species), ]
sp_all$Classification <- as.character(sp_all$Classification)

notes <- data.frame(
  Item = c("Source", "Classes",
           "Native", "Naturalized", "Invasive", "Endangered", "Subspecies_Flag = Y",
           "Filters", "Primer sets", "Caution", "2019 detections below threshold"),
  Detail = c(
    "eDNA metabarcoding of sediment, soil and water, Simone Pond and Thousand Palms Oasis (Coachella Valley, Riverside County, CA).",
    "Classification comes from the species-of-interest workbooks (GBIF-based), matched at species rank only.",
    "Native species documented in the Coachella Valley region (Riverside County).",
    "Non-native species established outside cultivation.",
    "Non-native species classified as invasive.",
    "Species flagged Endangered in the species-of-interest workbooks (see Threat_Status).",
    "The full species is not listed, but a subspecies is (see Threat_Status). Mapped as Native.",
    "At least 10 reads per sample, species and marker; species-level matches only; native species not documented locally excluded; taxa on the wrong marker excluded; samples with unreliable coordinates excluded.",
    "See sheet Marker_coverage. Not every primer set was run in every year, so species counts are not directly comparable across years.",
    "Names come from eDNA taxonomic assignment; some may be the nearest reference relative of the true species.",
    FOOTNOTES[["2019"]]),
  stringsAsFactors = FALSE)

cov_out <- cov[, setdiff(names(cov), c("fid", "geom")), drop = FALSE]
sheets <- c(list(Notes = notes), supp, list(All_years = blank_na(sp_all), Marker_coverage = cov_out))
write_xlsx(sheets, file.path(out_dir, "Oasis_Supplementary_Species_Classifications.xlsx"))
message("Supplementary table saved: ", file.path(out_dir, "Oasis_Supplementary_Species_Classifications.xlsx"))
