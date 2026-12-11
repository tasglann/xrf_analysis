# Simple XRF analysis for billets (or thick sections with a blank slide)
# Run:  Rscript xrf_analysis.R
library(ggplot2)
library(dplyr)
library(tidyr)

# ---- Settings ---------------------------------------------------------------
infile      <- "Earth Mat Scans(Sheet1).csv"
blank_scans <- c()       # thick sections: scan numbers of blank-slide scans, e.g. c(301, 302)
# Values are assumed to be wt% (GeoExploration / Oxide modes).
normalise <- TRUE        # rescale each spot's major oxides to add up to 100%

# ---- Read the file ----------------------------------------------------------
# Rows with text only in the first cell (e.g. "SKARN", "GRANITE") set the group
# for the scans below them. "< LOD" readings become NA.
header <- NULL; group <- "All"; rows <- list()
for (ln in readLines(infile, warn = FALSE)) {
  f <- trimws(strsplit(ln, ",")[[1]])
  if (length(f) == 0 || all(f == "")) next
  if ("File #" %in% f) { header <- f; next }                        # header row
  if (f[1] != "" && all(f[-1] == "")) { group <- f[1]; next }       # group label
  i <- match("File #", header)
  if (is.null(header) || !grepl("^[0-9]+$", f[i])) next             # not a scan
  if (max(which(f != "")) != max(which(header != ""))) {            # pasted under wrong header
    message("Scan ", f[i], ": columns don't line up with its header row - skipped")
    next
  }
  el <- which(paste(header, "Err") %in% header)                     # element columns
  rows[[length(rows) + 1]] <- data.frame(
    scan = as.integer(f[i]), group = group,
    method = f[match("Method", header)], element = header[el],
    value = suppressWarnings(as.numeric(f[el])))
}
d <- bind_rows(rows) |> mutate(value = ifelse(value > 0, value, NA))  # 0 = not detected

# If a scan was pasted in twice, keep only its first copy
dups <- unique(d$scan[duplicated(d[c("scan", "element")])])
if (length(dups) > 0) message("Scans pasted twice (first copy kept): ", paste(dups, collapse = ", "))
d <- d |> distinct(scan, element, .keep_all = TRUE)

# Keep only the most common measurement mode
d <- d |> filter(method == names(which.max(table(method))))

# Subtract the blank slide (only if blank scans are listed)
if (length(blank_scans) > 0) {
  blank <- d |> filter(scan %in% blank_scans) |>
    group_by(element) |> summarise(blank = mean(coalesce(value, 0)))
  d <- d |> filter(!scan %in% blank_scans) |> left_join(blank, by = "element") |>
    mutate(value = value - coalesce(blank, 0),
           value = ifelse(value > 0, value, NA))
}

# Keep elements detected in at least half of the scans
keep <- d |> group_by(element) |> summarise(det = mean(!is.na(value))) |>
  filter(det >= 0.5) |> pull(element)
d <- d |> filter(element %in% keep)
wide <- d |> select(scan, group, element, value) |>
  pivot_wider(names_from = element, values_from = value)

dir.create("figures", showWarnings = FALSE)
write.csv(wide, "figures/clean_data.csv", row.names = FALSE)
summary_tab <- d |> group_by(element, group) |>
  summarise(n = sum(!is.na(value)), mean = mean(value, na.rm = TRUE),
            sd = sd(value, na.rm = TRUE), .groups = "drop")
write.csv(summary_tab, "figures/summary_by_group.csv", row.names = FALSE)

# ---- Major oxides and total trace elements per scan -------------------------
# Elements reported as metals are converted to the oxides used in igneous
# geochemistry (Fe as total Fe2O3).
to_oxide <- function(ox, el, factor) {
  if (ox %in% names(wide)) wide[[ox]]
  else if (el %in% names(wide)) wide[[el]] * factor
  else NA_real_
}
ox <- data.frame(scan = wide$scan, group = wide$group,
                 SiO2  = to_oxide("SiO2",  "Si", 2.1393),
                 Al2O3 = to_oxide("Al2O3", "Al", 1.8895),
                 Fe2O3 = to_oxide("Fe2O3", "Fe", 1.4297),
                 CaO   = to_oxide("CaO",   "Ca", 1.3992),
                 MgO   = to_oxide("MgO",   "Mg", 1.6583),
                 K2O   = to_oxide("K2O",   "K",  1.2046),
                 TiO2  = to_oxide("TiO2",  "Ti", 1.6681))

# Normalise: the instrument's oxide totals are far from 100%, so rescale each
# spot so its major oxides sum to 100. (Na2O can't be measured by handheld XRF,
# so it is not included; normalised SiO2 will still read a few % high.)
ox_cols <- c("SiO2", "Al2O3", "Fe2O3", "CaO", "MgO", "K2O", "TiO2")
ox$raw_total <- rowSums(ox[ox_cols], na.rm = TRUE)
wt_label <- "wt%"
if (normalise) {
  ox[ox_cols] <- ox[ox_cols] / ox$raw_total * 100
  wt_label <- "wt%, normalised"
}

# Total trace elements (ppm) = everything except major/minor elements, S, Cl, P
not_trace <- c("SiO2", "Si", "Al2O3", "Al", "Fe", "Fe2O3", "Ca", "CaO", "MgO", "Mg",
               "K2O", "K", "Ti", "TiO2", "Mn", "MnO", "P", "P2O5", "S", "Cl")
trace_el <- setdiff(names(wide), c("scan", "group", not_trace))
ox$trace_ppm <- rowSums(wide[trace_el], na.rm = TRUE) * 1e4
write.csv(ox, "figures/oxides_and_trace_total.csv", row.names = FALSE)
message("Trace elements summed: ", paste(trace_el, collapse = ", "))

# ---- Figure 1: average major-oxide composition of each sample ---------------
# Bar = mean of all spots on the sample, error bar = 1 standard deviation.
ox_long <- ox |>
  pivot_longer(SiO2:TiO2, names_to = "oxide", values_to = "wt") |>
  filter(!is.na(wt)) |>
  mutate(oxide = factor(oxide, levels = c("SiO2", "Al2O3", "Fe2O3", "CaO", "MgO", "K2O", "TiO2")))
ox_mean <- ox_long |> group_by(group, oxide) |>
  summarise(mean = mean(wt), sd = sd(wt), .groups = "drop")

p1 <- ggplot(ox_mean, aes(group, mean, fill = group)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.2) +
  facet_wrap(~ oxide, scales = "free_y", nrow = 2) +
  labs(x = NULL, y = wt_label, fill = NULL,
       title = "Major-element composition by sample",
       subtitle = "Mean of all spots; error bars = 1 standard deviation") +
  theme_bw() +
  theme(legend.position = "bottom", axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
ggsave("figures/fig1_major_oxides.png", p1, width = 9, height = 6, dpi = 300)

# ---- Figure 2: SiO2 vs CaO --------------------------------------------------
# Little Cottonwood stock (granitic, Si-rich) intruded Ca-rich carbonate rock;
# skarn forms where the two react, so samples should plot between a high-SiO2 /
# low-CaO igneous end and a high-CaO carbonate/skarn end.
p2 <- ggplot(ox, aes(SiO2, CaO, colour = group)) +
  geom_point(size = 3) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.05, vjust = -0.6, size = 3.2,
           colour = "grey40", label = "more granitic →") +
  annotate("text", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.6, size = 3.2,
           colour = "grey40", label = "↑ more carbonate / skarn") +
  labs(x = bquote(SiO[2]~"("*.(wt_label)*")"), y = paste0("CaO (", wt_label, ")"), colour = NULL,
       title = expression(SiO[2]~"vs CaO")) +
  theme_bw()
ggsave("figures/fig2_silica_vs_cao.png", p2, width = 7, height = 5, dpi = 300)

# ---- Figure 3: total trace elements vs SiO2 ---------------------------------
p3 <- ggplot(ox, aes(SiO2, trace_ppm, colour = group)) +
  geom_point(size = 3) +
  labs(x = bquote(SiO[2]~"("*.(wt_label)*")"), y = "Total trace elements (ppm)", colour = NULL,
       title = expression("Total trace elements vs"~SiO[2])) +
  theme_bw()
ggsave("figures/fig3_trace_vs_silica.png", p3, width = 7, height = 5, dpi = 300)

# ---- Figure 4: PCA (do samples separate by overall chemistry?) --------------
m <- wide |> select(-scan, -group) |> select(where(~ !anyNA(.x) && sd(.x) > 0))
if (ncol(m) < 2) stop("Too few elements detected in every scan for a PCA.")
pca <- prcomp(log10(m), scale. = TRUE)

p4 <- ggplot(data.frame(pca$x, group = wide$group, scan = wide$scan),
             aes(PC1, PC2, colour = group, label = scan)) +
  geom_point(size = 3) +
  geom_text(vjust = -1, size = 2.5, show.legend = FALSE) +
  labs(x = "PC1 (Sr, Ba, Ni, Fe)",
       y = "PC2 (Rb, Nb, SiO2, Zn)",
       title = "PCA of sample chemistry", colour = NULL) +
  theme_bw()

ggsave("figures/fig4_pca.png", p4, width = 7, height = 5, dpi = 300)