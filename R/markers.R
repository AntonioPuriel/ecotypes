# Ecotypes view centred on hydrocarbon degradation (one HTML page, menu to choose the species).
#  1. Genomes x markers matrix (CANT-HYD and HADEG): rows in the order of the core-gene tree; one column per
#     marker. First the variable ones (missing from some complete genome), then the constant ones.
#     Absence from a genome < 90 % complete = inconclusive. Rust = present, but on a contig flagged by depth
#     or GC (possible plasmid or contig foreign to the bin).
#  2. Table of the variable markers: which genomes have them, whether their distribution matches a clade of
#     the tree (and its bootstrap), and whether a contig is flagged.
# Every marker has a role (R/marker_roles.tsv, or MARKER_ROLES=<file.tsv>): activation (the oxygenase that
# attacks the hydrocarbon; every CANT-HYD model), pathway (later steps) or generic (central metabolism or
# broad-specificity enzymes). Generic markers go to a folded matrix of their own, are hidden in the tables
# until ticked in the filter, and do not count for the ecotype signal or the summary.
# Usage: Rscript R/markers.R RESULTS_DIR [ecotypes_markers.html] [species ...]
#   RESULTS_DIR = the output directory of ecotypes_run.sh, or ecotypes_results.tar.gz unpacked.
#   PNG_DEBUG=<dir> also writes every matrix as PNG.

here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "common.R"))
A <- report_args("ecotypes_markers.html"); D <- A$dir

BOOT <- 95          # minimum bootstrap to call a group a "clade"; contig flags: HIGH, LOW, DGC in common.R

gen <- read_genomes(D)
res <- read_tsv(file.path(D, "tables/summary.tsv"), show_col_types = FALSE)
species <- if (length(A$species)) A$species else unique(gen$species)
stopifnot(all(species %in% gen$species))
SCOL <- study_colours(unique(gen$study))
COND <- read_conditions(gen)          # NULL without CONDITIONS=<file.tsv>
STUD <- read_studies()               # NULL without STUDIES=<file.tsv>
marks <- read_markers(D)

# Depth/GC flags of the contigs with markers
gcd <- read_gc_depth(D)
if (is.null(gcd)) gcd <- tibble(genome = character(), contig = character(), length = numeric(), gc = numeric(), depth = numeric(),
                                rel = numeric(), dgc = numeric(), high = logical(), low = logical(), gc_off = logical())
mc <- marks %>% distinct(genome, contig, marker) %>%
  left_join(gcd %>% select(genome, contig, length, gc, depth, rel, dgc, high, low, gc_off), by = c("genome", "contig")) %>%
  mutate(across(c(high, low, gc_off), ~ coalesce(., FALSE)),
         flag = high | gc_off,                                    # doubtful: possible plasmid or foreign contig
         note = paste0(ifelse(high, " [prof. alta / high depth]", ""), ifelse(low, " [prof. baja / low depth]", ""),
                       ifelse(gc_off, " [GC fuera / GC off]", "")))

short_name <- function(m) {                    # "HADEG:P0A185|ndoA|nahAB" -> "ndoA/nahAB"; "CANT-HYD:AlkB" -> "AlkB"
  ifelse(startsWith(m, "CANT-HYD:"), sub("CANT-HYD:", "", m),
         sapply(strsplit(sub("HADEG:", "", m), "|", fixed = TRUE), function(p) paste(if (length(p) > 1) p[-1] else p, collapse = "/")))
}
# Category (substrate) and pathway type (aerobic/anaerobic) of every marker.
# HADEG: all aerobic; substrate from its table Tables/7_All_pathways.csv (copied to hydrocarbons/hadeg_pathways.csv).
# CANT-HYD: from the description of every HMM (Khot et al. 2022).
CANTHYD <- tribble(~model, ~category, ~type,
  "AbcA_1", "aro", "an", "AbcA_2", "aro", "an", "AhyA", "alk", "an", "AssA", "alk", "an", "BssA", "aro", "an",
  "CmdA", "aro", "an", "EbdA", "aro", "an", "K27540", "aro", "an", "NmsA", "aro", "an",
  "AlkB", "alk", "ae", "AlmA_GroupI", "alk", "ae", "AlmA_GroupIII", "alk", "ae", "CYP153", "alk", "ae",
  "LadA_alpha", "alk", "ae", "LadA_beta", "alk", "ae", "LadB", "alk", "ae", "pBmoA", "alk", "ae", "pBmoB", "alk", "ae",
  "pBmoC", "alk", "ae", "PrmA", "alk", "ae", "PrmC", "alk", "ae", "sBmoX", "alk", "ae", "sBmoY", "alk", "ae", "sBmoZ", "alk", "ae",
  "DmpO", "aro", "ae", "DszC", "aro", "ae", "MAH_alpha", "aro", "ae", "MAH_beta", "aro", "ae", "NdoB", "aro", "ae",
  "NdoC", "aro", "ae", "non_NdoB_type", "aro", "ae", "TmoA_BmoA", "aro", "ae", "TmoB_BmoB", "aro", "ae", "TmoE", "aro", "ae",
  "TomA1", "aro", "ae", "TomA3", "aro", "ae", "TomA4", "aro", "ae")
HADEG_CAT <- c(A_Alkanes = "alk", B_Alkenes = "ale", C_Aromatics = "aro", D_Biosurfactants = "bio", E_Plastics = "pla")
hpw <- read_csv(file.path(D, "hydrocarbons/hadeg_pathways.csv"), show_col_types = FALSE) %>%
  distinct(Protein_ID, Compound, Pathway) %>% group_by(Protein_ID) %>%
  summarise(category = HADEG_CAT[Compound[1]], pathway = paste(unique(sub("^[A-E]_", "", Pathway)), collapse = "; "), .groups = "drop")
CAT <- tribble(~category, ~es, ~en, ~colour, ~rank,
  "alk", "Alcanos", "Alkanes", PAL$ochre, 1, "ale", "Alquenos", "Alkenes", PAL$clay, 2,
  "aro", "Arom\u00e1ticos", "Aromatics", PAL$umber, 3, "pla", "Pl\u00e1sticos", "Plastics", PAL$sand, 4,
  "bio", "Biosurfactantes", "Biosurfactants", PAL$sage, 5)
# Role of every marker: activation / pathway / generic (see the header)
ROLES <- read_tsv(Sys.getenv("MARKER_ROLES", file.path(here, "marker_roles.tsv")), comment = "#", show_col_types = FALSE)
role_of <- function(m) unname(vapply(m, function(x) {
  if (startsWith(x, "CANT-HYD:")) return("activation")
  genes <- strsplit(sub("^HADEG:", "", x), "|", fixed = TRUE)[[1]][-1]
  r <- ROLES$role[match(genes, ROLES$gene)]; r <- r[!is.na(r)]
  if (length(r)) r[1] else "pathway"
}, ""))
ROLE <- tribble(~role, ~es, ~en, ~rrank,
  "activation", "activaci\u00f3n", "activation", 1, "pathway", "ruta", "pathway", 2,
  "generic", "gen\u00e9rico o central", "generic or central", 3)
classify <- function(m) {
  tibble(marker = m) %>%
    mutate(db = ifelse(startsWith(marker, "CANT-HYD:"), "CANT-HYD", "HADEG"),
           model = sub("^CANT-HYD:", "", marker), pid = sub("\\|.*", "", sub("^HADEG:", "", marker))) %>%
    left_join(CANTHYD, by = "model") %>% left_join(hpw %>% rename(cat_h = category), by = c("pid" = "Protein_ID")) %>%
    mutate(category = coalesce(category, cat_h), type = ifelse(db == "HADEG", "ae", type),
           pathway = ifelse(db == "HADEG", pathway, NA), role = role_of(marker)) %>%
    # as.character: with no markers (a species without hits) ifelse() gives logical(0) and bind_rows() fails
    mutate(type = as.character(type), pathway = as.character(pathway), category = as.character(category)) %>%
    select(marker, category, type, pathway, role)
}

# Tree rooted on the genome farthest from the rest (the root is arbitrary; the groups do not depend on it)
read_tree <- function(sp) {
  tr <- read.tree(file.path(D, "trees", sp, "core.treefile"))
  d <- cophenetic(tr); og <- names(which.max(rowSums(d)))
  tr <- root(tr, outgroup = og, resolve.root = TRUE, edgelabel = TRUE)
  ladderize(tr)
}
# Groups of the tree: every internal node defines one side (its tips) and the rest
tree_groups <- function(tr) {
  n <- Ntip(tr); out <- list()
  if (tr$Nnode < 2) return(out)
  for (k in (n + 2):(n + tr$Nnode)) {
    tips <- extract.clade(tr, k)$tip.label
    if (length(tips) < 2 || length(tips) > n - 2) next
    b <- suppressWarnings(as.numeric(tr$node.label[k - n]))
    out[[length(out) + 1]] <- list(tips = tips, boot = ifelse(is.na(b), 0, b))
  }
  out
}
# Does the distribution of a marker (among complete genomes) match a group of the tree?
# pres = every genome with the marker (a presence counts even in an incomplete genome);
# abs = complete genomes without it (only those absences are reliable)
match_tree <- function(pres, abs, gr) {
  if (length(abs) == 0) return(list(kind = "constant", boot = NA, side = NULL))
  if (length(pres) == 0) return(list(kind = "none", boot = NA, side = NULL))
  if (length(pres) == 1) return(list(kind = "one", boot = NA, side = pres))
  if (length(abs) == 1) return(list(kind = "missing1", boot = NA, side = abs))
  best <- NULL
  for (g in gr) {
    gain <- all(pres %in% g$tips) && !any(abs %in% g$tips)      # the clade has it and the rest do not
    loss <- all(abs %in% g$tips) && !any(pres %in% g$tips)      # the clade lacks it
    if ((gain || loss) && (is.null(best) || g$boot > best$boot)) { best <- g; best$sense <- if (gain) "gain" else "loss" }
  }
  if (is.null(best)) list(kind = "scattered", boot = NA, side = NULL) else
    list(kind = if (best$boot >= BOOT) "clade" else "weak_clade", boot = best$boot, side = best$tips, sense = best$sense)
}

analyse <- function(sp) {
  g <- gen %>% filter(species == sp)
  comp <- g$genome[g$complete_90]
  hc <- read_tsv(file.path(D, "tables", paste0(sp, "_hydrocarbons.tsv")), show_col_types = FALSE,
                 col_types = cols(marker = col_character(), reliable_absence_in = col_character(), .default = col_guess()))
  tr <- read_tree(sp); gr <- tree_groups(tr)
  long <- hc %>% select(-reliable_absence_in) %>% pivot_longer(-marker, names_to = "genome", values_to = "copies")
  fl <- mc %>% filter(genome %in% g$genome) %>% group_by(genome, marker) %>%
    summarise(flag = any(flag), low = any(low),
              detail = paste(sprintf("%s: %.0f\u00d7 (%.2f\u00d7 med.), GC %.3f (%+.3f)%s", contig, depth, rel, gc, dgc, note), collapse = "<br>"),
              .groups = "drop")
  long <- long %>% left_join(fl, by = c("genome", "marker")) %>%
    mutate(flag = coalesce(flag, FALSE), low = coalesce(low, FALSE))
  var <- hc %>% transmute(marker, variable = !is.na(reliable_absence_in) & reliable_absence_in != "") %>%
    left_join(classify(hc$marker), by = "marker")
  if (any(is.na(var$category))) stop("Markers without a category in ", sp, ": ", paste(var$marker[is.na(var$category)], collapse = ", "))
  cla <- lapply(var$marker[var$variable], function(m) {
    x <- long %>% filter(marker == m)
    pres_c <- x$genome[x$copies > 0 & x$genome %in% comp]; abs <- x$genome[x$copies == 0 & x$genome %in% comp]
    r <- if (length(pres_c) == 0) list(kind = "only_incomplete", boot = NA) else match_tree(x$genome[x$copies > 0], abs, gr)
    tibble(marker = m, kind = r$kind, boot = r$boot,
           clade_txt = if (is.null(r$sense)) "" else paste(r$side, collapse = " + "),
           sense = if (is.null(r$sense)) "" else r$sense, pres = paste(pres_c, collapse = ", "),
           abs = paste(abs, collapse = ", "), n_pres = length(pres_c), n_abs = length(abs),
           incomplete_with = paste(long$genome[long$marker == m & !long$genome %in% comp & long$copies > 0], collapse = ", "),
           flag = any(long$flag[long$marker == m & long$copies > 0]),
           low = any(long$low[long$marker == m & long$copies > 0]))
  }) %>% bind_rows()
  if (nrow(cla) == 0) cla <- tibble(marker = character(), kind = character(), boot = numeric(), clade_txt = character(),
                                    sense = character(), flag = logical(), low = logical())
  cla <- cla %>% left_join(var %>% select(marker, category, type, pathway, role), by = "marker")
  deg <- var$marker[var$role != "generic"]          # the ecotype signal and the summary use these only
  list(g = g, comp = comp, hc = hc, tr = tr, long = long, var = var, cla = cla,
       vard = var %>% filter(marker %in% deg), clad = cla %>% filter(marker %in% deg))
}

KIND_ES <- c(clade = "coincide con un clado", weak_clade = "coincide con un grupo poco soportado",
             scattered = "no sigue el \u00e1rbol", one = "solo en un genoma", missing1 = "falta solo en un genoma",
             only_incomplete = "solo en genomas < 90 % (no concluyente)")
KIND_EN <- c(clade = "matches a clade", weak_clade = "matches a weakly supported group",
             scattered = "does not follow the tree", one = "in one genome only", missing1 = "missing from one genome only",
             only_incomplete = "only in genomes < 90 % (inconclusive)")

fig_matrix <- function(a, sp, roles = c("activation", "pathway"), suffix = "") {
  g <- a$g; tr <- a$tr
  keep <- a$var$marker[a$var$role %in% roles]
  if (length(keep) == 0) return(p(class = "note", t2("Sin marcadores de hidrocarburos.", "No hydrocarbon markers.")))
  a$var <- a$var %>% filter(marker %in% keep); a$long <- a$long %>% filter(marker %in% keep)
  p0 <- ggtree(tr)
  tips <- p0$data %>% filter(isTip) %>% select(label, y)
  n <- nrow(tips); xmax <- max(p0$data$x)
  ord <- tips$label[order(tips$y)]
  patt <- a$long %>% mutate(p = as.integer(copies > 0)) %>% select(marker, genome, p) %>%
    pivot_wider(names_from = genome, values_from = p) %>% select(marker, all_of(ord))
  patt$key <- apply(patt[, ord], 1, paste, collapse = "")
  # columns: variable then constant; within each block by category, then by pattern
  cols <- a$var %>% left_join(patt %>% select(marker, key), by = "marker") %>%
    left_join(CAT %>% select(category, colour, rank), by = "category") %>%
    left_join(ROLE %>% select(role, rrank), by = "role") %>%
    mutate(db = ifelse(startsWith(marker, "CANT-HYD"), 1, 2)) %>%
    arrange(desc(variable), rrank, rank, desc(key), db, short_name(marker)) %>%
    mutate(i = row_number() + ifelse(variable, 0, 1))          # gap between variable and constant
  # scale: the tree takes 2 inches; every column 0.2; labels ~0.068 inches per character
  u <- xmax / 2; w <- 0.2 * u
  L <- max(nchar(sprintf("%s  %.0f %% *", g$genome, g$completeness)))
  x0 <- xmax * 1.03 + (L * 0.068 + 0.15) * u
  if (!is.null(COND)) { xs <- x0 + 0.5 * w; x0 <- x0 + 1.5 * w }   # room for the condition strip
  comp <- setNames(g$complete_90, g$genome)
  cel <- a$long %>% inner_join(cols %>% select(marker, i, variable, category, type, pathway, role), by = "marker") %>%
    left_join(CAT %>% select(category, cat_es = es, cat_en = en), by = "category") %>%
    left_join(ROLE %>% select(role, role_es = es, role_en = en), by = "role") %>%
    mutate(info_es = paste0(cat_es, " (", role_es, ")", ifelse(type == "an", " \u2014 <b>ANAEROBIA</b>", " \u2014 aerobia"),
                            ifelse(is.na(pathway), "", paste0(" \u2014 ", esc(pathway))), "<br>"),
           info_en = paste0(cat_en, " (", role_en, ")", ifelse(type == "an", " \u2014 <b>ANAEROBIC</b>", " \u2014 aerobic"),
                            ifelse(is.na(pathway), "", paste0(" \u2014 ", esc(pathway))), "<br>")) %>%
    left_join(tips, by = c("genome" = "label")) %>%
    mutate(state = case_when(copies > 0 & flag ~ "flag", copies > 0 & low ~ "low", copies > 0 ~ "present",
                             comp[genome] ~ "absent", TRUE ~ "nc"),
           x = x0 + i * w,
           cpl = sprintf("%.1f", g$completeness[match(genome, g$genome)]),
           tt = tt2(paste0("<b>", esc(marker), "</b><br>", info_es, genome, " (", cpl, " %)<br>",
                           ifelse(copies > 0, paste0(copies, " gen(es)<br>", coalesce(detail, "")),
                                  ifelse(state == "absent", "Ausente (genoma \u2265 90 %: ausencia fiable)", "Ausente, pero genoma < 90 %: no concluyente")),
                           ifelse(state == "flag", paste0("<br><b style='color:", PAL$rust, "'>Contig dudoso: profundidad alta o GC fuera (pl\u00e1smido o ajeno)</b>"),
                                  ifelse(state == "low", "<br><b>Profundidad baja: quiz\u00e1 solo en parte de la poblaci\u00f3n</b>", ""))),
                    paste0("<b>", esc(marker), "</b><br>", info_en, genome, " (", cpl, " %)<br>",
                           ifelse(copies > 0, paste0(copies, " gene(s)<br>", coalesce(detail, "")),
                                  ifelse(state == "absent", "Absent (genome \u2265 90 %: reliable absence)", "Absent, but genome < 90 %: inconclusive")),
                           ifelse(state == "flag", paste0("<br><b style='color:", PAL$rust, "'>Flagged contig: high depth or GC off (plasmid or foreign)</b>"),
                                  ifelse(state == "low", "<br><b>Low depth: perhaps only in part of the population</b>", "")))))
  lab <- g %>% transmute(label = genome, txt = sprintf("%s  %.0f %%%s", genome, completeness, ifelse(complete_90, "", " *")), study = study)
  head <- cols %>% mutate(x = x0 + i * w, txt = paste0(short_name(marker), ifelse(type == "an", " [an]", "")),
                          face = ifelse(role == "activation", "bold", "plain"))
  blocks <- cols %>% group_by(variable) %>% summarise(a = min(i), b = max(i), .groups = "drop") %>%
    mutate(txt = ifelse(variable, "Variable / variables", "Constant / constantes"))
  # right edge, in columns: the last column or the end of a block title (~0.068 inches per character), whichever is longer
  right <- max(max(cols$i) + 1, blocks$a + nchar(blocks$txt) * 0.068 / 0.2)
  p <- p0 %<+% lab +
    geom_tiplab(aes(label = txt, colour = study), size = 3.2, offset = xmax * 0.03) +
    scale_colour_manual(values = SCOL, guide = "none") +
    geom_tile_interactive(data = cel, aes(x = x, y = y, fill = state, tooltip = tt, data_id = paste(marker, genome)),
                          width = w * 0.9, height = 0.9, inherit.aes = FALSE) +
    geom_text(data = cel %>% filter(copies > 1), aes(x = x, y = y, label = copies), size = 2.6, colour = "white", inherit.aes = FALSE) +
    geom_tile(data = head, aes(x = x, y = n + 0.85), width = w * 0.9, height = 0.4, fill = head$colour, inherit.aes = FALSE) +
    geom_text(data = head, aes(x = x, y = n + 1.2, label = txt, fontface = face), angle = 90, hjust = 0, size = 2.9, colour = PAL$fg, inherit.aes = FALSE) +
    geom_segment(data = blocks, aes(x = x0 + (a - 0.45) * w, xend = x0 + (b + 0.45) * w, y = 0.3, yend = 0.3), colour = PAL$muted, inherit.aes = FALSE) +
    geom_text(data = blocks, aes(x = x0 + (a - 0.45) * w, y = ifelse(variable, -0.1, -0.7), label = txt), hjust = 0, size = 3, colour = PAL$muted, inherit.aes = FALSE) +
    scale_fill_manual(values = c(present = PAL$accent, low = PAL$light_olive, flag = PAL$rust, absent = PAL$surface, nc = PAL$line), guide = "none") +
    geom_tile(data = cel %>% filter(state == "absent"), aes(x = x, y = y), width = w * 0.9, height = 0.9,
              fill = NA, colour = PAL$sage, linewidth = 0.2, inherit.aes = FALSE) +
    (if (!is.null(COND)) cond_layers(p0$data %>% filter(isTip) %>% select(label, x, y), xs, w, COND, n + 1.2)) +
    coord_cartesian(clip = "off") + xlim(0, x0 + right * w) + ylim(-1, n + 6) +
    theme(plot.margin = margin(5, 5, 5, 5), plot.background = element_rect(fill = PAL$surface, colour = NA))
  width <- x0 / u + 0.2 * right + 0.2
  if (nzchar(Sys.getenv("PNG_DEBUG"))) ggsave(file.path(Sys.getenv("PNG_DEBUG"), paste0(sp, "_markers", suffix, ".png")), p,
                                               width = width, height = 2 + 0.32 * n, dpi = 110)
  girafe(ggobj = p, width_svg = width, height_svg = 2 + 0.32 * n,
         options = list(opts_hover(css = paste0("stroke:", PAL$fg, ";stroke-width:1px;")), opts_tooltip(css = tooltip_css),
                        opts_sizing(rescale = TRUE, width = 1)))
}

chip <- function(colour) span(class = "chip", style = paste0("background:", colour), "")

table_var <- function(a) {
  if (nrow(a$cla) == 0) return(p(t2("Sin marcadores variables.", "No variable markers.")))
  x <- a$cla %>% mutate(o = match(kind, c("clade", "weak_clade", "missing1", "one", "scattered", "only_incomplete"))) %>%
    left_join(CAT %>% select(category, cat_es = es, cat_en = en, colour, rank), by = "category") %>%
    left_join(ROLE %>% select(role, role_es = es, role_en = en, rrank), by = "role") %>%
    arrange(rrank == 3, o, rank, marker)
  tags$table(class = "res var",
    tags$thead(tags$tr(tags$th(t2("Marcador", "Marker")), tags$th(t2("Categor\u00eda", "Category")),
                       tags$th(t2("Presente en (\u2265 90 %)", "Present in (\u2265 90 %)")),
                       tags$th(t2("Ausente en (\u2265 90 %)", "Absent from (\u2265 90 %)")), tags$th(t2("Tambi\u00e9n en (< 90 %)", "Also in (< 90 %)")),
                       tags$th(t2("Frente al \u00e1rbol", "Versus the tree")), tags$th(t2("Alerta", "Flag")))),
    tags$tbody(lapply(seq_len(nrow(x)), function(k) {
      r <- x[k, ]
      tags$tr(class = paste(r$kind, if (r$flag) "flagged" else ""), `data-cat` = r$category, `data-type` = r$type,
              `data-role` = r$role, style = if (r$role == "generic") "display:none" else NULL,
              tags$td(tags$b(short_name(r$marker)), br(), span(class = "id", r$marker)),
              tags$td(chip(r$colour), t2(r$cat_es, r$cat_en),
                      if (r$type == "an") tags$b(t2(" (anaerobia)", " (anaerobic)")) else span(class = "id", t2(" (aerobia)", " (aerobic)")),
                      br(), if (r$role == "activation") tags$b(t2(r$role_es, r$role_en)) else span(class = "id", t2(r$role_es, r$role_en)),
                      if (!is.na(r$pathway)) tagList(br(), span(class = "id", r$pathway))),
              tags$td(r$pres), tags$td(r$abs), tags$td(r$incomplete_with),
              tags$td(t2(paste0(KIND_ES[r$kind], ifelse(is.na(r$boot), "", sprintf(" (bootstrap %.0f)", r$boot)),
                                switch(r$sense, gain = paste0(": lo tiene solo el clado ", r$clade_txt),
                                       loss = paste0(": le falta al clado ", r$clade_txt), "")),
                         paste0(KIND_EN[r$kind], ifelse(is.na(r$boot), "", sprintf(" (bootstrap %.0f)", r$boot)),
                                switch(r$sense, gain = paste0(": only clade ", r$clade_txt, " has it"),
                                       loss = paste0(": missing from clade ", r$clade_txt), "")))),
              tags$td(if (r$flag) t2("contig dudoso", "flagged contig") else "",
                      if (r$low) span(class = "low", t2("prof. baja", "low depth")) else ""))
    })))
}

# Variable-marker table, collapsible: the tree + matrix stays always visible. Open at load only when the
# species has an ecotype signal (a marker that follows a clade with bootstrap >= BOOT and no flagged contig).
var_block <- function(a) {
  if (nrow(a$cla) == 0) return(tagList(h3(t2("Marcadores variables", "Variable markers")), table_var(a)))
  n <- nrow(a$clad); nc <- sum(a$clad$kind == "clade"); nf <- sum(a$clad$flag); ng <- nrow(a$cla) - n
  sig <- any(a$clad$kind == "clade" & !a$clad$flag)
  tags$details(class = "vt", `data-sig` = if (sig) "1" else "0", open = if (sig) NA else NULL,
    tags$summary(span(class = "vh", t2("Marcadores variables", "Variable markers")),
                 # &middot; as an HTML entity: with R 4.1 on Windows, a middle dot pasted to numbers comes out garbled
                 span(class = "vc", t2(HTML(paste0(n, " &middot; ", nc, " siguen un clado", if (nf) paste0(" &middot; ", nf, " con alerta") else "",
                                                   if (ng) paste0(" &middot; +", ng, " gen&eacute;ricos") else "")),
                                       HTML(paste0(n, " &middot; ", nc, " follow a clade", if (nf) paste0(" &middot; ", nf, " flagged") else "",
                                                   if (ng) paste0(" &middot; +", ng, " generic") else ""))),
                      span(class = "vis"))),
    table_var(a))
}

AN <- setNames(lapply(species, function(e) { cat("Analysing", e, "\n"); analyse(e) }), species)

summ <- bind_rows(lapply(species, function(e) {
  a <- AN[[e]]; r <- res %>% filter(species == e)
  tibble(species = e, genomes = r$genomes, studies = r$studies, complete = r$complete_90,
         markers = nrow(a$vard), variable = sum(a$vard$variable), activation = sum(a$vard$role == "activation"),
         clade = sum(a$clad$kind == "clade"), weak = sum(a$clad$kind == "weak_clade"),
         flagged = sum(a$clad$flag), ani_min = r$ani_min,
         anaerobic = sum(a$vard$type == "an"),
         generic = nrow(a$var) - nrow(a$vard), generic_var = sum(a$var$variable) - sum(a$vard$variable),
         by_cat = list(a$vard %>% count(category, variable)))
})) %>% arrange(desc(clade), desc(variable))
cat("\n"); print(as.data.frame(summ %>% select(-by_cat)))
all_var <- bind_rows(lapply(AN, function(a) a$var))
cat("\nMarkers by role (rows species x marker):\n"); print(table(all_var$role, ifelse(all_var$variable, "variable", "constant")))
cat("\nMarkers by category and pathway type (rows species x marker; variable = missing from some complete genome):\n")
print(table(all_var$category, paste(all_var$type, ifelse(all_var$variable, "variable", "constant"))))
cat("\nVariable markers by kind (all species):\n")
print(table(unlist(lapply(AN, function(a) a$cla$kind))))

# Colour chips per category: "n markers (v variable)"
chips <- function(pc) {
  pc <- pc %>% group_by(category) %>% summarise(v = sum(n[variable]), n = sum(n), .groups = "drop") %>%   # v first: n is overwritten by its sum
    left_join(CAT, by = "category") %>% arrange(rank)
  tagList(lapply(seq_len(nrow(pc)), function(k) span(class = "cc", chip(pc$colour[k]), t2(pc$es[k], pc$en[k]), sprintf(" %d (%d)", pc$n[k], pc$v[k]))))
}

table_res <- tags$table(class = "res",
  tags$thead(tags$tr(lapply(list(c("Especie", "Species"), c("Genomas", "Genomes"), c("Estudios", "Studies"), c("\u2265 90 %", "\u2265 90 %"),
                                 c("Marcadores", "Markers"), c("De activaci\u00f3n", "Activation"), c("Variables", "Variable"), c("Siguen un clado (bootstrap \u2265 95)", "Follow a clade (bootstrap \u2265 95)"),
                                 c("Grupo poco soportado", "Weak group"), c("Con contig dudoso", "Flagged contig"), c("ANI m\u00edn.", "Min. ANI"),
                                 c("Por categor\u00eda: marcadores (variables)", "By category: markers (variable)"), c("Anaerobios", "Anaerobic"),
                                 c("Gen\u00e9ricos (variables), aparte", "Generic (variable), apart")),
                            function(c) tags$th(t2(c[1], c[2]))))),
  tags$tbody(lapply(seq_len(nrow(summ)), function(k) {
    r <- summ[k, ]
    tags$tr(onclick = row_click(match(r$species, species)), class = if (r$ani_min < 96) "boundary" else NULL,
            tags$td(r$species), tags$td(r$genomes), tags$td(studies_text(r$studies)), tags$td(r$complete),
            tags$td(r$markers), tags$td(r$activation), tags$td(r$variable), tags$td(tags$b(r$clade)), tags$td(r$weak), tags$td(r$flagged),
            tags$td(sprintf("%.2f", r$ani_min)), tags$td(chips(r$by_cat[[1]])), tags$td(r$anaerobic),
            tags$td(class = "id", sprintf("%d (%d)", r$generic, r$generic_var)))
  })))
# Filter of the variable-marker tables by category and pathway type (applies to every species)
filter_box <- div(class = "filter", strong(t2("Filtrar marcadores variables: ", "Filter variable markers: ")),
  lapply(seq_len(nrow(CAT)), function(k) tags$label(tags$input(type = "checkbox", class = "fcat", value = CAT$category[k], checked = NA, onchange = "filterRows()"),
                                                   chip(CAT$colour[k]), t2(CAT$es[k], CAT$en[k]))),
  " | ",
  tags$label(tags$input(type = "checkbox", class = "ftype", value = "ae", checked = NA, onchange = "filterRows()"), t2("aerobias", "aerobic")),
  tags$label(tags$input(type = "checkbox", class = "ftype", value = "an", checked = NA, onchange = "filterRows()"), t2("anaerobias", "anaerobic")),
  " | ",
  tags$label(tags$input(type = "checkbox", id = "fgen", onchange = "filterRows()"), t2("mostrar gen\u00e9ricos y centrales", "show generic and central")),
  toggle_buttons())
legend_cat <- p(class = "note", t2("Franja de color sobre cada columna = categor\u00eda: ", "Colour strip above each column = category: "),
  lapply(seq_len(nrow(CAT)), function(k) span(class = "cc", chip(CAT$colour[k]), t2(CAT$es[k], CAT$en[k]))),
  t2(" \u00b7 [an] = anaerobia; en negrita, enzimas de activaci\u00f3n (todo CANT-HYD y las oxigenasas iniciales de HADEG); el resto, pasos siguientes de la ruta.",
     " \u00b7 [an] = anaerobic; bold, activation enzymes (all CANT-HYD and the initial oxygenases of HADEG); the rest, later steps of the pathway."))
study_legend <- tagList(lapply(names(SCOL), function(s) span(class = "cc", span(style = paste0("color:", SCOL[[s]], ";font-weight:bold"), s))))

sections <- lapply(seq_along(species), function(k) {
  sp <- species[k]; a <- AN[[sp]]; r <- summ %>% filter(species == sp)
  cat("Figure of", sp, "\n")
  div(id = paste0("sp", k), class = "sp",
      h2(sp),
      p(t2(sprintf("%d genomas (%s; %d completos \u2265 90 %%). %d marcadores de degradaci\u00f3n (%d de activaci\u00f3n); %d variables, de los que %d siguen un clado con bootstrap \u2265 %d. Aparte, %d gen\u00e9ricos o centrales.",
                   r$genomes, studies_text(r$studies), r$complete, r$markers, r$activation, r$variable, r$clade, BOOT, r$generic),
           sprintf("%d genomes (%s; %d \u2265 90 %% complete). %d degradation markers (%d activation); %d variable, of which %d follow a clade with bootstrap \u2265 %d. Apart, %d generic or central.",
                   r$genomes, studies_text(r$studies), r$complete, r$markers, r$activation, r$variable, r$clade, BOOT, r$generic))),
      if (r$ani_min < 96) p(class = "warn", t2(sprintf("ANI m\u00ednimo %.2f: hay genomas cerca del l\u00edmite de especie; una diferencia entre clados puede ser entre dos especies, no entre ecotipos.", r$ani_min),
                                               sprintf("Min. ANI %.2f: some genomes are close to the species boundary; a difference between clades may be between two species, not ecotypes.", r$ani_min))),
      p(t2("Por categor\u00eda, marcadores (variables): ", "By category, markers (variable): "), chips(r$by_cat[[1]]),
        if (r$anaerobic > 0) tags$b(t2(sprintf(" \u00b7 %d anaerobios", r$anaerobic), sprintf(" \u00b7 %d anaerobic", r$anaerobic))) else
          span(class = "id", t2(" \u00b7 ning\u00fan marcador anaerobio", " \u00b7 no anaerobic marker"))),
      h3(t2("Marcadores por genoma", "Markers per genome")),
      legend_cat,
      cond_legend(COND, a$g$genome),
      fig_matrix(a, sp),
      if (r$generic > 0) fold("rs", FALSE,
        t2("Genes gen\u00e9ricos o de metabolismo central", "Generic or central-metabolism genes"),
        t2(HTML(sprintf("%d &middot; %d variables", r$generic, r$generic_var)), HTML(sprintf("%d &middot; %d variable", r$generic, r$generic_var))),
        p(class = "note", t2("Esterasas y despolimerasas (\u00abpl\u00e1sticos\u00bb de HADEG), P450 y BVMO de familias amplias, estr\u00e9s oxidativo y rutas centrales (\u03b2-cetoadipato, fenilacetato, homogentisato...). Est\u00e1n en muchas bacterias que no degradan hidrocarburos: no cuentan para la se\u00f1al de ecotipo. Lista en R/marker_roles.tsv.",
                             "Esterases and depolymerases (HADEG \u201cplastics\u201d), broad-family P450 and BVMO, oxidative stress and central pathways (beta-ketoadipate, phenylacetate, homogentisate...). Many bacteria that do not degrade hydrocarbons have them: they do not count for the ecotype signal. List in R/marker_roles.tsv.")),
        fig_matrix(a, sp, "generic", "_generic")),
      var_block(a))
})

n_an <- sum(all_var$type == "an" & all_var$role != "generic")
an_models <- paste(CANTHYD$model[CANTHYD$type == "an"], collapse = ", ")
col_txt <- function(x, col) span(style = paste0("color:", col, ";font-weight:bold"), x)
guide <- tags$details(open = NA, class = "guide",
  tags$summary(strong(t2("C\u00f3mo leer esta p\u00e1gina (clic para ocultar)", "How to read this page (click to hide)"))),
  div(class = "en",
    p(strong("The question: "), "within a species, is there a group of genomes (an ecotype) with a different repertoire of hydrocarbon-degradation genes? ",
      "Only hydrocarbon markers (CANT-HYD and HADEG) are shown; genomes also differ in other genes, but those are not shown here."),
    tags$ul(
      tags$li(strong("Matrix. "), "Rows = genomes in the order of the core-gene tree, coloured by study (", study_legend, "); the number is completeness, * = below 90 %. ",
              "Columns = markers (bold: activation enzymes; hover for the database and pathway). On the left the ", strong("variable"), " ones (missing from some complete genome); on the right the ", strong("constant"), " ones (present in every complete genome; they may be missing from some genome < 90 %)."),
      tags$li(strong("Categories and pathway type. "), "All hydrocarbon-related degradation genes are searched: alkanes, alkenes, aromatics (including PAHs and sulfur compounds such as dibenzothiophene), plastics and biosurfactants. ",
              "HADEG only has aerobic enzymes. Anaerobic ones come from CANT-HYD (", an_models, "): ",
              strong(if (n_an == 0) "none appears in these species" else sprintf("%d appear (species \u00d7 marker)", n_an)), ". ",
              "Note: HADEG \u201cplastics\u201d are mostly generic esterases and depolymerases (est, phaZ, pegC); their presence does not prove that the organism degrades plastic."),
      tags$li(strong("Three kinds of marker. "), strong("Activation"), " (bold): the enzyme that attacks the hydrocarbon (alkane monooxygenases, initial dioxygenases of aromatics; every CANT-HYD model). ",
              strong("Pathway"), ": later steps of the same pathways (e.g. alkG/rubA, nahC, bphD, xylE). ",
              strong("Generic or central"), ": esterases, broad-family P450 and BVMO, oxidative stress and central pathways common to many bacteria; they are shown apart, folded under the matrix, hidden in the tables (tick \u201cshow generic\u201d in the filter) and left out of the ecotype signal. The list is in R/marker_roles.tsv."),
      tags$li(col_txt("Olive", PAL$accent), ": present (number = copies if more than one). White: absent from a genome \u2265 90 % (reliable absence). ",
              col_txt("Grey", PAL$sage), ": absent from a genome < 90 % (inconclusive: it may be missing from the bin). ",
              col_txt("Rust", PAL$rust), sprintf(": present, but on a flagged contig (depth > %.1f times the genome median, or GC more than %.2f away; and outside the central 90 %% of that genome): possibly a plasmid or a contig foreign to the bin. ", HIGH, DGC),
              col_txt("Light olive", PAL$light_olive), sprintf(": present on a low-depth contig (< %.1f times the median): perhaps only part of the population has it (strain variation), or it is foreign.", LOW)),
      tags$li(strong("Ecotype signal: "), "a variable marker whose distribution (present / absent, complete genomes only) matches a clade of the tree with bootstrap \u2265 95, and with no flagged contig. ",
              "If several markers of the same pathway (e.g. nah, xyl, bph) follow the same clade, the signal is stronger."),
      tags$li(strong("False alarms: "), "\u201cIn one genome only\u201d is usually bin contamination or a plasmid; \u201cdoes not follow the tree\u201d, isolated loss or gain (or horizontal transfer). ",
              "The root of the tree is arbitrary (the most distant genome); the groups do not depend on it."))),
  div(class = "es",
    p(strong("La pregunta: "), "dentro de una especie, \u00bfhay un grupo de genomas (un ecotipo) con un repertorio distinto de genes de degradaci\u00f3n de hidrocarburos? ",
      "Solo se miran los marcadores de hidrocarburos (CANT-HYD y HADEG); en otros genes los genomas tambi\u00e9n difieren, pero aqu\u00ed no se muestran."),
    tags$ul(
      tags$li(strong("Matriz. "), "Filas = genomas en el orden del \u00e1rbol de genes n\u00facleo, con el color de su estudio (", study_legend, "); el n\u00famero es la completitud, * = menos de 90 %. ",
              "Columnas = marcadores (en negrita, enzimas de activaci\u00f3n; al pasar el rat\u00f3n, la base y la ruta). A la izquierda los ", strong("variables"), " (faltan en alg\u00fan genoma completo); a la derecha los ", strong("constantes"), " (presentes en todos los genomas completos; pueden faltar en alguno < 90 %)."),
      tags$li(strong("Categor\u00edas y v\u00eda. "), "Se buscan todos los genes de degradaci\u00f3n relacionados con hidrocarburos: alcanos, alquenos, arom\u00e1ticos (incluidos PAH y compuestos azufrados como el dibenzotiofeno), pl\u00e1sticos y biosurfactantes. ",
              "HADEG solo tiene enzimas aerobias. Las anaerobias vienen de CANT-HYD (", an_models, "): ",
              strong(if (n_an == 0) "ninguna aparece en estas especies" else sprintf("aparecen %d (especie \u00d7 marcador)", n_an)), ". ",
              "Ojo: los \u00abpl\u00e1sticos\u00bb de HADEG son sobre todo esterasas y despolimerasas gen\u00e9ricas (est, phaZ, pegC); su presencia no prueba que el organismo degrade pl\u00e1stico."),
      tags$li(strong("Tres tipos de marcador. "), strong("Activaci\u00f3n"), " (en negrita): la enzima que ataca el hidrocarburo (monooxigenasas de alcanos, dioxigenasas iniciales de arom\u00e1ticos; todo CANT-HYD). ",
              strong("Ruta"), ": pasos siguientes de esas rutas (p. ej. alkG/rubA, nahC, bphD, xylE). ",
              strong("Gen\u00e9ricos o centrales"), ": esterasas, P450 y BVMO de familias amplias, estr\u00e9s oxidativo y rutas centrales comunes a muchas bacterias; van aparte, plegados bajo la matriz, ocultos en las tablas (marcar \u00abmostrar gen\u00e9ricos\u00bb en el filtro) y fuera de la se\u00f1al de ecotipo. La lista est\u00e1 en R/marker_roles.tsv."),
      tags$li(col_txt("Oliva", PAL$accent), ": presente (n\u00famero = copias si hay m\u00e1s de una). Blanco: ausente en un genoma \u2265 90 % (ausencia fiable). ",
              col_txt("Gris", PAL$sage), ": ausente en un genoma < 90 % (no concluyente: puede faltar por el bin). ",
              col_txt("\u00d3xido", PAL$rust), sprintf(": presente, pero en un contig dudoso (profundidad > %.1f veces la mediana del genoma, o GC a m\u00e1s de %.2f; y fuera del 90 %% central de ese genoma): posible pl\u00e1smido o contig ajeno al bin. ", HIGH, DGC),
              col_txt("Oliva claro", PAL$light_olive), sprintf(": presente en un contig con profundidad baja (< %.1f veces la mediana): quiz\u00e1 solo lo tiene parte de la poblaci\u00f3n (variaci\u00f3n entre cepas), o es ajeno.", LOW)),
      tags$li(strong("Se\u00f1al de ecotipo: "), "un marcador variable cuyo reparto (presente / ausente, solo en genomas completos) coincide con un clado del \u00e1rbol con bootstrap \u2265 95, y sin contig dudoso. ",
              "Si varios marcadores de la misma ruta (p. ej. nah, xyl, bph) siguen el mismo clado, la se\u00f1al es m\u00e1s fuerte."),
      tags$li(strong("Falsas alarmas: "), "\u00abSolo en un genoma\u00bb suele ser contaminaci\u00f3n del bin o un pl\u00e1smido; \u00abno sigue el \u00e1rbol\u00bb, p\u00e9rdida o ganancia sueltas (o transferencia horizontal). ",
              "La ra\u00edz del \u00e1rbol es arbitraria (el genoma m\u00e1s alejado); los grupos no dependen de ella."))))

js_filter <- "
function filterRows(){
  var cs = Array.from(document.querySelectorAll('.fcat:checked')).map(function(e){ return e.value; });
  var ts = Array.from(document.querySelectorAll('.ftype:checked')).map(function(e){ return e.value; });
  var gen = document.getElementById('fgen').checked;
  document.querySelectorAll('table.var tr[data-cat]').forEach(function(r){
    r.style.display = (cs.indexOf(r.dataset.cat) >= 0 && ts.indexOf(r.dataset.type) >= 0 &&
                       (gen || r.dataset.role != 'generic')) ? '' : 'none'; });
  // Filter on: open the tables with visible rows and show 'n of m'. Filter off: back to the state at load.
  var full = document.querySelectorAll('.fcat:not(:checked), .ftype:not(:checked)').length == 0;
  document.querySelectorAll('details.vt').forEach(function(d){
    var rows = Array.from(d.querySelectorAll('tbody tr')).filter(function(r){ return gen || r.dataset.role != 'generic'; }), n = 0;
    rows.forEach(function(r){ if (r.style.display != 'none') n++; });
    d.open = full ? d.dataset.sig == '1' : n > 0;
    d.querySelector('.vis').innerHTML = full ? '' :
      ' &middot; <span class=\"es\">' + n + ' de ' + rows.length + ' visibles</span><span class=\"en\">' + n + ' of ' + rows.length + ' shown</span>'; }); }"
css_extra <- paste(
  sprintf("table.res tbody tr{cursor:default} tr.clade td:nth-child(6){color:%s;font-weight:bold} tr.flagged td:last-child{color:%s;font-weight:bold}", PAL$accent, PAL$rust),
  sprintf(".id{color:%s;font-size:11px} .low{font-weight:bold;margin-left:4px}", PAL$muted),
  ".chip{display:inline-block;width:11px;height:11px;border-radius:2px;margin-right:3px;vertical-align:-1px}",
  sprintf(".cc{white-space:nowrap;margin-right:8px} .filter{background:%s;border:1px solid %s;border-radius:6px;padding:6px 12px;margin:8px 0;font-size:13px}", PAL$surface, PAL$line),
  ".filter label{margin-right:10px;white-space:nowrap;cursor:pointer} table.res:not(.var) tbody tr{cursor:pointer}",
  ".filter{display:flex;flex-wrap:wrap;align-items:center;gap:4px 0} .tg{margin-left:auto}")
n_sig <- sum(sapply(AN, function(a) any(a$clad$kind == "clade" & !a$clad$flag)))
page <- tags$html(tags$head(tags$meta(charset = "utf-8"), tags$title("Ecotypes: hydrocarbon markers"), theme_head(), tags$style(HTML(page_css(css_extra)))),
                  tags$body(class = "en", lang_buttons(),
                            h1(t2("Ecotipos: genes de degradaci\u00f3n de hidrocarburos", "Ecotypes: hydrocarbon-degradation genes")),
                            p(class = "note", t2(sprintf("%d especies; estudios: %s.", length(species), paste(names(SCOL), collapse = ", ")),
                                                 sprintf("%d species; studies: %s.", length(species), paste(names(SCOL), collapse = ", ")))),
                            studies_block(STUD, gen %>% filter(species %in% !!species), COND),
                            guide,
                            # Summary table: collapsible like the variable-marker tables, open at load; class rs, not vt,
                            # so that "open/close all" and the filter leave it alone
                            tags$details(class = "rs", open = NA,
                              tags$summary(span(class = "vh", t2("Resumen por especie", "Summary by species")),
                                           span(class = "vc", t2(HTML(paste0(length(species), " especies &middot; ", n_sig, " con se&ntilde;al de ecotipo")),
                                                                 HTML(paste0(length(species), " species &middot; ", n_sig, " with an ecotype signal"))))),
                              table_res,
                              p(class = "note", t2("Clic en una fila para ver esa especie. Resaltadas, ANI m\u00ednimo < 96 %.",
                                                   "Click a row to see that species. Highlighted, min. ANI < 96 %."))),
                            p(t2("Especie: ", "Species: "), species_menu(species)), filter_box, sections, tags$script(page_js(js_filter))))
save_page(page, A$out)
