# Interactive exploration of the ecotypes results (one HTML page, menu to choose the species).
#  1. Per species: core-gene tree + presence patterns of the accessory genes. Each column is a pattern
#     (which genomes have the gene); on top, how many clusters follow it and how many carry a hydrocarbon
#     marker. Hover: genomes, number of clusters and markers.
#  2. Per species: depth versus GC of every contig of every genome, with the contigs that carry hydrocarbon
#     markers highlighted. A contig far above its bin is a multicopy plasmid or foreign to the bin.
# Usage: Rscript R/explore.R RESULTS_DIR [ecotypes_explore.html] [species ...]
#   RESULTS_DIR = the output directory of ecotypes_run.sh, or ecotypes_results.tar.gz unpacked.
#   PNG_DEBUG=<dir> also writes every figure as PNG.

here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "common.R"))
A <- report_args("ecotypes_explore.html"); D <- A$dir

gen <- read_genomes(D)
species <- if (length(A$species)) A$species else unique(gen$species)
stopifnot(all(species %in% gen$species))
marks <- read_markers(D)
COND <- read_conditions(gen)          # NULL without CONDITIONS=<file.tsv>
STUD <- read_studies()               # NULL without STUDIES=<file.tsv>
gcd <- read_gc_depth(D)
res <- read_tsv(file.path(D, "tables/summary.tsv"), show_col_types = FALSE)

fig_patterns <- function(sp) {
  g <- gen %>% filter(species == sp)
  tree <- ladderize(read.tree(file.path(D, "trees", sp, "core.treefile")))
  pan <- read_tsv(file.path(D, "tables", paste0(sp, "_pangenome.tsv")), show_col_types = FALSE)
  # markers as text: if the first 1000 rows are empty, readr guesses logical and loses them
  acc <- read_tsv(file.path(D, "tables", paste0(sp, "_accessory.tsv")), show_col_types = FALSE,
                  col_types = cols(cluster = col_character(), markers = col_character(),
                                   absent_in_complete = col_character(), .default = col_guess()))
  p0 <- ggtree(tree)
  tips <- p0$data %>% filter(isTip) %>% select(label, y)
  ord <- tips$label[order(tips$y)]
  m <- as.matrix(pan[, ord]) > 0
  pattern <- apply(m, 1, function(r) paste(as.integer(r), collapse = ""))
  mark_cl <- setNames(acc$markers, acc$cluster)
  t <- tibble(cluster = pan$cluster, pattern = pattern, reliable = pan$cluster %in% acc$cluster,
              mark = ifelse(is.na(mark_cl[pan$cluster]), "", mark_cl[pan$cluster])) %>%
    filter(!grepl("^1+$", pattern), !grepl("^0+$", pattern))
  pt_all <- t %>% group_by(pattern) %>%
    summarise(n = n(), n_reliable = sum(reliable), n_mark = sum(mark != ""),
              marks = paste(head(unique(unlist(strsplit(mark[mark != ""], ";"))), 25), collapse = ", "),
              .groups = "drop") %>%
    arrange(desc(n))
  # patterns of a single cluster are noise: not drawn, unless they carry a hydrocarbon marker
  pt <- pt_all %>% filter(n >= 2 | n_mark > 0) %>% mutate(i = row_number())
  hidden <- pt_all %>% filter(n < 2 & n_mark == 0)
  bit <- function(p) strsplit(p, "")[[1]] == "1"
  pt <- pt %>%
    mutate(yes = sapply(pattern, function(p) paste(ord[bit(p)], collapse = ", ")),
           no = sapply(pattern, function(p) paste(ord[!bit(p)], collapse = ", ")),
           tt = tt2(paste0("<b>Presente en:</b> ", yes, "<br><b>Ausente en:</b> ", no, "<br>", n, " clusters (", n_reliable, " fiables)",
                           ifelse(n_mark > 0, paste0("<br><b>", n_mark, " con marcador:</b> ", esc(marks)), "")),
                    paste0("<b>Present in:</b> ", yes, "<br><b>Absent from:</b> ", no, "<br>", n, " clusters (", n_reliable, " reliable)",
                           ifelse(n_mark > 0, paste0("<br><b>", n_mark, " with marker:</b> ", esc(marks)), ""))))
  xmax <- max(p0$data$x); x0 <- xmax * 2; w <- xmax * 2.2 / max(nrow(pt), 15)
  # room for the condition strip: wider than a column (there can be hundreds), no title (the bars are above)
  if (!is.null(COND)) { ws <- max(w, xmax * 0.05); xs <- x0 + ws / 2; x0 <- x0 + ws + max(w, xmax * 0.02) }
  # plain cells; the tooltip goes once per column, on a transparent rectangle over the whole column
  cells <- bind_rows(lapply(seq_len(nrow(pt)), function(k)
    tibble(i = pt$i[k], y = seq_along(ord), present = bit(pt$pattern[k]), n_mark = pt$n_mark[k])))
  hmax <- max(pt$n); h <- 2.5
  lab <- g %>% transmute(label = genome, txt = sprintf("%s (%.1f %%%s)", genome, completeness, ifelse(complete_90, "", ", < 90 %")))
  p <- p0 %<+% lab + geom_tiplab(aes(label = txt), size = 3, offset = xmax * 0.03, colour = PAL$fg) +
    geom_tile(data = cells, aes(x = x0 + i * w, y = y, fill = ifelse(present, ifelse(n_mark > 0, "m", "p"), "a")),
              width = w * 0.9, height = 0.9, inherit.aes = FALSE) +
    geom_rect(data = pt, aes(xmin = x0 + i * w - w * 0.45, xmax = x0 + i * w + w * 0.45,
                             ymin = length(ord) + 0.7, ymax = length(ord) + 0.7 + h * n / hmax), fill = PAL$sage, inherit.aes = FALSE) +
    geom_rect(data = pt %>% filter(n_mark > 0),
              aes(xmin = x0 + i * w - w * 0.45, xmax = x0 + i * w + w * 0.45,
                  ymin = length(ord) + 0.7, ymax = length(ord) + 0.7 + h * pmax(n_mark / hmax, 0.04)), fill = PAL$rust, inherit.aes = FALSE) +
    geom_rect_interactive(data = pt, aes(xmin = x0 + i * w - w * 0.5, xmax = x0 + i * w + w * 0.5, ymin = 0.5,
                                         ymax = length(ord) + 0.7 + h * n / hmax, tooltip = tt, data_id = pattern),
                          fill = "transparent", colour = NA, inherit.aes = FALSE) +
    scale_fill_manual(values = c(p = PAL$accent, m = PAL$rust, a = PAL$accent_soft), guide = "none") +
    annotate("text", x = x0, y = length(ord) + 0.7 + h, hjust = 0, vjust = 0, size = 3, colour = PAL$muted,
             label = sprintf("Clusters per pattern / por patr\u00f3n (max. %d; rust / \u00f3xido: marker / marcador)", hmax)) +
    labs(caption = if (nrow(hidden)) sprintf("Not drawn: %d patterns of a single cluster without markers / Sin dibujar: %d patrones de un solo cluster sin marcadores.",
                                              nrow(hidden), nrow(hidden)) else NULL) +
    (if (!is.null(COND)) cond_layers(p0$data %>% filter(isTip) %>% select(label, x, y), xs, ws, COND)) +
    coord_cartesian(clip = "off") + xlim(0, x0 + (nrow(pt) + 1) * w) +
    theme(plot.margin = margin(5, 5, 5, 5), plot.background = element_rect(fill = PAL$surface, colour = NA),
          plot.caption = element_text(colour = PAL$muted, size = 8))
  hgt <- 2.2 + 0.45 * length(ord)
  if (nzchar(Sys.getenv("PNG_DEBUG"))) ggsave(file.path(Sys.getenv("PNG_DEBUG"), paste0(sp, "_patterns.png")), p, width = 11, height = hgt, dpi = 110)
  girafe(ggobj = p, width_svg = 11, height_svg = hgt,
         options = list(opts_hover(css = paste0("fill:", PAL$fg, ";fill-opacity:0.12;stroke:", PAL$fg, ";stroke-width:1px;")), opts_tooltip(css = tooltip_css)))
}

# Depth versus GC. Tens of thousands of contigs as SVG points make a page of ~100 MB, so the bulk of
# every genome is drawn as a density of tiles (bp of contig per tile, no tooltip), and only the contigs
# that matter are interactive points: those with hydrocarbon markers and those flagged by depth or GC.
fig_gc <- function(sp) {
  g <- gen %>% filter(species == sp)
  mk <- marks %>% filter(genome %in% g$genome) %>% group_by(genome, contig) %>%
    summarise(markers = paste(unique(marker), collapse = ", "), .groups = "drop")
  d <- gcd %>% filter(genome %in% g$genome) %>% left_join(mk, by = c("genome", "contig")) %>%
    mutate(has = !is.na(markers), flagged = high | low | gc_off,
           why_es = paste0(ifelse(high, " [profundidad alta]", ""), ifelse(low, " [profundidad baja]", ""), ifelse(gc_off, " [GC fuera]", "")),
           why_en = paste0(ifelse(high, " [high depth]", ""), ifelse(low, " [low depth]", ""), ifelse(gc_off, " [GC off]", "")),
           head = paste0("<b>", genome, " | ", contig, "</b><br>", format(length, big.mark = " "), " bp; GC ", sprintf("%.3f", gc), "; "),
           tt = tt2(paste0(head, sprintf("%.0f\u00d7 (%.2f veces la mediana del bin)", depth, rel), why_es,
                           ifelse(has, paste0("<br><b>Marcadores:</b> ", esc(markers)), "")),
                    paste0(head, sprintf("%.0f\u00d7 (%.2f times the bin median)", depth, rel), why_en,
                           ifelse(has, paste0("<br><b>Markers:</b> ", esc(markers)), ""))),
           id = paste(genome, contig))
  if (nrow(d) == 0) return(p(class = "note", t2("Sin profundidad para estos genomas.", "No depth for these genomes.")))
  med <- d %>% group_by(genome) %>% summarise(m = median(depth), q90 = quantile(depth, 0.9), .groups = "drop")
  pts <- d %>% filter(has | flagged)
  p <- ggplot(d, aes(gc, depth)) +
    geom_bin_2d(aes(weight = length), bins = 40) +
    scale_fill_gradient(low = PAL$accent_soft, high = PAL$accent, trans = "log10", guide = "none") +
    geom_hline(data = med, aes(yintercept = m), linetype = 2, colour = PAL$muted) +
    geom_hline(data = med, aes(yintercept = q90), linetype = 3, colour = PAL$sage) +
    geom_point_interactive(data = pts %>% filter(!has), aes(size = length, tooltip = tt, data_id = id), colour = PAL$umber, alpha = 0.6) +
    geom_point_interactive(data = pts %>% filter(has), aes(size = length, tooltip = tt, data_id = id), colour = PAL$rust, alpha = 0.9) +
    scale_y_log10() + scale_size_area(max_size = 4, guide = "none") +
    facet_wrap(~genome, ncol = 4) +
    labs(x = "GC", y = "Mean depth / profundidad media (log)",
         caption = paste0("Tiles: contigs of the genome. Dashed: median; dotted: p90. Rust: hydrocarbon marker; brown: flagged by depth or GC.\n",
                          "Casillas: contigs del genoma. Discontinua: mediana; punteada: p90. \u00d3xido: marcador de hidrocarburos; marr\u00f3n: alerta de profundidad o GC.")) +
    theme_bw(base_size = 10) +
    theme(strip.background = element_rect(fill = PAL$accent_soft, colour = PAL$line), panel.border = element_rect(colour = PAL$line),
          panel.grid = element_line(colour = PAL$bg), text = element_text(colour = PAL$fg))
  hgt <- 2.8 * ceiling(nrow(g) / 4) + 0.8
  if (nzchar(Sys.getenv("PNG_DEBUG"))) ggsave(file.path(Sys.getenv("PNG_DEBUG"), paste0(sp, "_gc.png")), p, width = 11, height = hgt, dpi = 90, bg = "white")
  girafe(ggobj = p, width_svg = 11, height_svg = hgt,
         options = list(opts_hover(css = paste0("stroke:", PAL$fg, ";stroke-width:1.5px;")), opts_tooltip(css = tooltip_css)))
}

# Contigs with hydrocarbon markers, and how many of them are out of their genome's cloud (same flag as
# the markers page: depth above HIGH times the median, or GC off; low depth alone is not counted)
gc_counts <- function(sp) {
  g <- gen %>% filter(species == sp)
  x <- marks %>% filter(genome %in% g$genome) %>% distinct(genome, contig) %>%
    left_join(gcd %>% select(genome, contig, high, gc_off), by = c("genome", "contig"))
  list(mk = nrow(x), out = sum(coalesce(x$high | x$gc_off, FALSE)))
}

sections <- lapply(seq_along(species), function(k) {
  sp <- species[k]; r <- res %>% filter(species == sp)
  cat("Figures of", sp, "\n")
  div(id = paste0("sp", k), class = "sp",
      h2(sp),
      p(t2(sprintf("%d genomas (%s; %d completos \u2265 90 %%), ANI m\u00edn. %.2f; n\u00facleo %d clusters, accesorios fiables %d, accesorios con marcador %d.",
                   r$genomes, studies_text(r$studies), r$complete_90, r$ani_min, r$core, r$reliable_accessory, r$accessory_with_marker),
           sprintf("%d genomes (%s; %d \u2265 90 %% complete), min. ANI %.2f; core %d clusters, reliable accessory %d, accessory with marker %d.",
                   r$genomes, studies_text(r$studies), r$complete_90, r$ani_min, r$core, r$reliable_accessory, r$accessory_with_marker))),
      h3(t2("1. \u00c1rbol de n\u00facleo y patrones de presencia de los genes accesorios",
            "1. Core-gene tree and presence patterns of accessory genes")),
      p(class = "note", t2("Columnas = combinaciones de genomas que comparten genes; barra = cu\u00e1ntos genes tiene cada combinaci\u00f3n. Buscar: una columna alta que coincida con un clado del \u00e1rbol.",
                           "Columns = combinations of genomes that share genes; bar = how many genes each combination has. Look for: a tall column that matches a clade of the tree.")),
      cond_legend(COND, gen$genome[gen$species == sp]),
      fig_patterns(sp),
      # Figure 2 collapsible (the tree of figure 1 always shows); open at load only when a contig with a
      # hydrocarbon marker is out of its genome's cloud (high depth or GC off)
      if (is.null(gcd)) tagList(h3(t2("2. Profundidad frente a GC de los contigs", "2. Contig depth versus GC")),
                                p(class = "note", t2("(sin tabla de GC y profundidad)", "(no GC and depth table)"))) else {
        k <- gc_counts(sp)
        fold("vt", k$out > 0, t2("2. Profundidad frente a GC de los contigs", "2. Contig depth versus GC"),
             t2(HTML(paste0(k$mk, " contigs con marcador &middot; ", k$out, " fuera de la nube")),
                HTML(paste0(k$mk, " contigs with a marker &middot; ", k$out, " out of the cloud"))),
             p(class = "note", t2("Cada punto es un contig. Un contig de un gen interesante que se sale de la nube de su genoma probablemente no es de ese genoma (o es un pl\u00e1smido).",
                                  "Each point is a contig. A contig with an interesting gene that falls outside its genome\u2019s cloud probably does not belong to that genome (or is a plasmid).")),
             fig_gc(sp))
      })
})

col_txt <- function(x, col) span(style = paste0("color:", col, ";font-weight:bold"), x)
guide <- tags$details(open = NA, class = "guide",
  tags$summary(strong(t2("C\u00f3mo leer las figuras (clic para ocultar)", "How to read the figures (click to hide)"))),
  div(class = "en",
    h4("The question"),
    p("The genomes of one species come from different assemblies (samples, time points, studies). Is there a group of them ",
      "(a possible ecotype) with genes of its own that the others lack? For example, genes to degrade aromatics."),
    h4("Figure 1: tree + columns + bars"),
    tags$ol(
      tags$li(strong("Tree (left). "), "The genomes of the species, grouped by similarity of their core genes ",
              "(those shared by all). Genomes close in the tree = more similar to each other. In brackets, completeness."),
      tags$li(strong("Rows. "), "Each row of the grid is a genome, level with its leaf in the tree."),
      tags$li(strong("Columns. "), "The genes of all genomes are grouped into families (clusters). Each family is checked ",
              "genome by genome: does it have it or not? All families with the same answer form one column. ",
              "Genes shared by all (the core) are not drawn, because they show no differences."),
      tags$li(strong("Colours. "), col_txt("Olive", PAL$accent), ": that genome has the genes of the column. Pale: it does not. ",
              col_txt("Rust", PAL$rust), ": it has them and among those genes there is at least one hydrocarbon gene (CANT-HYD or HADEG)."),
      tags$li(strong("Bars (top). "), "How many genes each column has; the rust part, how many of them are hydrocarbon genes. ",
              "A column with 3 genes is noise; with hundreds, a real difference."),
      tags$li(strong("Mouse. "), "Hovering over a column or its bar shows which genomes have it, which do not, how many genes and which markers.")),
    h4("What to look for, and what not"),
    tags$ul(
      tags$li(strong("Ecotype signal: "), "a tall column with exactly the genomes of one clade of the tree. If it is also rust, the group has hydrocarbon genes of its own."),
      tags$li(strong("False alarm 1, incomplete genome: "), "a genome that is, say, 63 % complete lacks genes only because ",
              "the bin is incomplete. A tall \u201call but that one\u201d column will appear. ",
              "That is why absences only count in genomes \u2265 90 % complete."),
      tags$li(strong("False alarm 2, contaminated bin: "), "a very tall \u201conly one genome\u201d column is usually material from another ",
              "organism placed in that bin. Check it with figure 2.")),
    h4("Figure 2: depth versus GC"),
    p("One panel per genome. Horizontal position = GC of the contig; vertical = how many times it was read ",
      "(depth, log scale). The contigs of one genome form a compact cloud, because they share GC and abundance: ",
      "it is drawn as ", col_txt("olive tiles", PAL$accent), " (darker = more base pairs). Dashed line: the genome\u2019s median; dotted: its 90th percentile. ",
      "Points (hover for details): ", col_txt("rust", PAL$rust), " = contig with a hydrocarbon gene; ",
      col_txt("brown", PAL$umber), " = contig far from the cloud by depth or GC. Size = contig length. ",
      strong("If a rust contig sits far from the cloud"), " (much higher or lower, or with a different GC), that gene probably ",
      "does not belong to the genome: it is bin contamination or a plasmid with a different copy number.")),
  div(class = "es",
    h4("La pregunta"),
    p("Los genomas de una especie salen de distintos ensamblajes (muestras, tiempos, estudios). \u00bfHay un grupo de ellos ",
      "(un posible ecotipo) que tenga genes propios que los dem\u00e1s no tienen? Por ejemplo, genes para degradar arom\u00e1ticos."),
    h4("Figura 1: \u00e1rbol + columnas + barras"),
    tags$ol(
      tags$li(strong("\u00c1rbol (izquierda). "), "Los genomas de la especie, agrupados por parecido en sus genes n\u00facleo ",
              "(los que tienen todos). Genomas juntos en el \u00e1rbol = m\u00e1s parecidos entre s\u00ed. Entre par\u00e9ntesis, la completitud."),
      tags$li(strong("Filas. "), "Cada fila de la cuadr\u00edcula es un genoma, a la altura de su hoja del \u00e1rbol."),
      tags$li(strong("Columnas. "), "Los genes de todos los genomas se agrupan en familias (clusters). Cada familia se ",
              "mira genoma por genoma: \u00bfla tiene o no? Todas las familias con la misma respuesta forman una columna. ",
              "Los genes que tienen todos (el n\u00facleo) no se dibujan, porque no muestran diferencias."),
      tags$li(strong("Colores. "), col_txt("Oliva", PAL$accent), ": ese genoma tiene los genes de la columna. P\u00e1lido: no los tiene. ",
              col_txt("\u00d3xido", PAL$rust), ": los tiene y entre esos genes hay alguno de hidrocarburos (CANT-HYD o HADEG)."),
      tags$li(strong("Barras (arriba). "), "Cu\u00e1ntos genes hay en cada columna; la parte \u00f3xido, cu\u00e1ntos de ellos son de hidrocarburos. ",
              "Una columna con 3 genes es ruido; con cientos, una diferencia real."),
      tags$li(strong("Rat\u00f3n. "), "Al pasar sobre una columna o su barra: en qu\u00e9 genomas est\u00e1, en cu\u00e1les no, cu\u00e1ntos genes y qu\u00e9 marcadores.")),
    h4("Qu\u00e9 buscar y qu\u00e9 no"),
    tags$ul(
      tags$li(strong("Se\u00f1al de ecotipo: "), "una columna alta con justo los genomas de un clado del \u00e1rbol. Si adem\u00e1s es \u00f3xido, el grupo tiene genes de hidrocarburos propios."),
      tags$li(strong("Falsa alarma 1, genoma incompleto: "), "a un genoma con, por ejemplo, 63 % de completitud le faltan genes ",
              "solo porque el bin est\u00e1 incompleto. Saldr\u00e1 una columna alta \u00abtodos menos ese\u00bb. ",
              "Por eso las ausencias solo cuentan en genomas de 90 % o m\u00e1s."),
      tags$li(strong("Falsa alarma 2, bin contaminado: "), "una columna alt\u00edsima de \u00absolo un genoma\u00bb suele ser material de otro ",
              "organismo metido en ese bin. Se comprueba con la figura 2.")),
    h4("Figura 2: profundidad frente a GC"),
    p("Un panel por genoma. Posici\u00f3n horizontal = GC del contig; vertical = cu\u00e1ntas veces se ley\u00f3 ",
      "(profundidad, escala log). Los contigs de un mismo genoma forman una nube compacta, porque comparten GC y abundancia: ",
      "se dibuja como ", col_txt("casillas oliva", PAL$accent), " (m\u00e1s oscuro = m\u00e1s pares de bases). L\u00ednea discontinua: la mediana del genoma; punteada: su percentil 90. ",
      "Puntos (pasar el rat\u00f3n para ver detalles): ", col_txt("\u00f3xido", PAL$rust), " = contig con un gen de hidrocarburos; ",
      col_txt("marr\u00f3n", PAL$umber), " = contig alejado de la nube por profundidad o GC. Tama\u00f1o = largo del contig. ",
      strong("Si un contig \u00f3xido queda lejos de la nube"), " (mucho m\u00e1s arriba o abajo, o con otro GC), ese gen probablemente ",
      "no es del genoma: es contaminaci\u00f3n del bin o un pl\u00e1smido con otro n\u00famero de copias.")))

cols_res <- list(c("Especie", "Species"), c("Genomas", "Genomes"), c("Estudios", "Studies"),
                 c("\u2265 90 %", "\u2265 90 %"), c("N\u00facleo", "Core"), c("Accesorios fiables", "Reliable accessory"),
                 c("Con marcador", "With marker"), c("ANI m\u00edn.", "Min. ANI"))
table_res <- tags$table(class = "res",
  tags$thead(tags$tr(lapply(cols_res, function(c) tags$th(t2(c[1], c[2]))))),
  tags$tbody(lapply(seq_along(species), function(k) {
    sp_k <- species[k]; r <- res %>% filter(species == sp_k)
    tags$tr(onclick = row_click(k), class = if (r$ani_min < 96) "boundary" else NULL,
            tags$td(sp_k), tags$td(r$genomes), tags$td(studies_text(r$studies)), tags$td(r$complete_90),
            tags$td(r$core), tags$td(r$reliable_accessory), tags$td(r$accessory_with_marker),
            tags$td(sprintf("%.2f", r$ani_min)))
  })))
note_res <- p(class = "note", t2(
  "Clic en una fila para ver esa especie. Resaltadas, ANI m\u00ednimo < 96 %: algunos genomas quedan cerca del l\u00edmite de especie (95 %) y el \u00e1rbol puede juntar dos especies.",
  "Click a row to see that species. Highlighted, min. ANI < 96 %: some genomes are close to the species boundary (95 %) and the tree may mix two species."))

page <- tags$html(tags$head(tags$meta(charset = "utf-8"), tags$title("Ecotypes: exploration"), theme_head(), tags$style(HTML(page_css(".menu{display:flex;align-items:center;margin:12px 0} .menu .tg{margin-left:auto}")))),
                  tags$body(class = "en", lang_buttons(),
                            h1(t2("Ecotipos: exploraci\u00f3n", "Ecotypes: exploration")),
                            studies_block(STUD, gen %>% filter(species %in% !!species), COND),
                            guide,
                            fold("rs", TRUE, t2("Resumen por especie", "Summary by species"),
                                 t2(HTML(paste0(length(species), " especies &middot; ", nrow(gen %>% filter(species %in% !!species)), " genomas")),
                                    HTML(paste0(length(species), " species &middot; ", nrow(gen %>% filter(species %in% !!species)), " genomes"))),
                                 table_res, note_res),
                            div(class = "menu", span(t2("Especie: ", "Species: "), species_menu(species)), toggle_buttons()), sections,
                            tags$script(page_js())))
save_page(page, A$out)
