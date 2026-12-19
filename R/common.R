# Shared helpers of the ecotypes reports (sourced by explore.R and markers.R).

suppressPackageStartupMessages({
  library(ape); library(ggtree); library(ggplot2); library(ggiraph); library(dplyr); library(readr)
  library(tidyr); library(htmltools); library(stringr)
})

# Colours: olive and rust on light green-grey backgrounds (desert palette)
PAL <- list(bg = "#f3f5ef", surface = "#ffffff", fg = "#1d2419", muted = "#5d6757", line = "#d8ddcd",
            accent = "#5b6e2c", accent_soft = "#e6ebd6", rust = "#a3552f", rust_soft = "#f6e6dc",
            sage = "#9aa58f", sand = "#d9c9a0", ochre = "#c8963e", clay = "#b8735a", umber = "#6b4f3a",
            light_olive = "#b5c97a", grey = "#7a7f86")
# One colour per study, in order of appearance (not olive or rust: those mean present / flagged)
study_colours <- function(studies) {
  cols <- c(PAL$umber, PAL$ochre, PAL$grey, PAL$clay, PAL$sage)
  setNames(rep_len(cols, length(studies)), studies)
}

# Command line: RESULTS [OUTPUT.html] [species ...]
report_args <- function(default_out) {
  a <- commandArgs(TRUE)
  if (length(a) < 1 || !dir.exists(a[1])) stop("Usage: Rscript ", default_out, " RESULTS_DIR [OUTPUT.html] [species ...]", call. = FALSE)
  out <- if (length(a) >= 2 && grepl("\\.html$", a[2])) a[2] else default_out
  sp <- a[-seq_len(if (length(a) >= 2 && grepl("\\.html$", a[2])) 2 else 1)]
  list(dir = a[1], out = out, species = sp)
}

read_genomes <- function(D) {
  read_tsv(file.path(D, "tables/genomes.tsv"), show_col_types = FALSE,
           col_types = cols(genome = col_character(), species = col_character(), study = col_character(),
                            .default = col_guess()))
}

# Hydrocarbon markers of every gene (same rules as ecotypes_tables.py), with genome and contig
read_markers <- function(D) {
  cl <- readLines(file.path(D, "hydrocarbons/canthyd.tbl")); cl <- cl[!startsWith(cl, "#")]
  ch <- tibble(gene = sub("\\s.*", "", cl), marker = paste0("CANT-HYD:", str_split_fixed(str_squish(cl), " ", 4)[, 3]))
  hd <- read_tsv(file.path(D, "hydrocarbons/hadeg.tsv"), col_names = FALSE, show_col_types = FALSE,
                 col_types = cols(.default = col_character()))
  hd <- tibble(gene = hd$X1, marker = paste0("HADEG:", hd$X2))
  bind_rows(ch, hd) %>% distinct() %>%
    mutate(genome = sub("\\|.*", "", gene), contig = sub("_[0-9]+$", "", sub(".*\\|", "", gene)))
}

# Contig flags (fixed threshold AND outside the central 90 % of its genome, because some bins are very heterogeneous):
HIGH <- 1.5         # depth > 1.5 x median and > p95 -> multicopy plasmid or foreign contig
LOW <- 0.5          # depth < 0.5 x median and < p5 -> region of only part of the population (strains) or foreign
DGC <- 0.05         # GC more than 0.05 from the median and outside p5-p95 of its genome -> foreign
read_gc_depth <- function(D) {
  f <- file.path(D, "tables/contig_gc_depth.tsv.gz")
  x <- if (file.exists(f)) read_tsv(f, show_col_types = FALSE, col_types = cols(genome = col_character(), contig = col_character())) else NULL
  if (is.null(x) || nrow(x) == 0) return(NULL)
  x %>% group_by(genome) %>%
    mutate(rel = depth / median(depth), dgc = gc - median(gc),
           high = rel > HIGH & rel > quantile(rel, 0.95),
           low = rel < LOW & rel < quantile(rel, 0.05),
           gc_off = abs(dgc) > DGC & (dgc < quantile(dgc, 0.05) | dgc > quantile(dgc, 0.95))) %>% ungroup()
}

esc <- function(x) htmltools::htmlEscape(x)
# Text read from the user's files (STUDIES, CONDITIONS) as HTML with every non-ASCII character as an entity
# (&#243;): with R 4.1 on Windows, accented text read from a file comes out garbled in the page otherwise
ent <- function(x) unname(vapply(enc2utf8(esc(x)), function(s) {
  cp <- utf8ToInt(s); paste0(ifelse(cp > 127, sprintf("&#%d;", cp), vapply(cp, intToUtf8, "")), collapse = "")
}, ""))
hent <- function(x) HTML(ent(x))
# Bilingual text: every sentence in two <span> (.es and .en); the ES/EN button changes the class of <body>
tt2 <- function(es, en) paste0("<span class='es'>", es, "</span><span class='en'>", en, "</span>")
t2 <- function(es, en) tagList(span(class = "es", es), span(class = "en", en))

# Optional condition of every sample (e.g. oxic / anoxic): CONDITIONS=<file.tsv>, with a column condition and
# either sample (the genome name before its first ".", e.g. BB_T1-D) or genome. Optional column colour.
# The levels keep the order of the file and, without colours, go from sand to umber (light to dark), so an
# ordered gradient (oxic, suboxic, anoxic) reads as one. Returns NULL when CONDITIONS is not set.
read_conditions <- function(gen) {
  f <- Sys.getenv("CONDITIONS")
  if (!nzchar(f)) return(NULL)
  x <- read_tsv(f, show_col_types = FALSE, col_types = cols(.default = col_character()), comment = "#")
  key <- intersect(c("genome", "sample"), names(x))[1]
  if (!"condition" %in% names(x) || is.na(key)) stop("CONDITIONS: needs a column condition and a column sample or genome", call. = FALSE)
  x <- x %>% filter(!is.na(condition), condition != "")
  cond <- setNames(x$condition, x[[key]])[if (key == "genome") gen$genome else sub("\\..*", "", gen$genome)]
  lev <- unique(x$condition)
  col <- if ("colour" %in% names(x)) x$colour[match(lev, x$condition)] else
    colorRampPalette(c(PAL$sand, PAL$umber))(max(length(lev), 2))[seq_along(lev)]
  if (any(is.na(cond))) message(sum(is.na(cond)), " genomes without a condition (grey)")
  list(of = setNames(unname(cond), gen$genome), colours = setNames(col, lev))
}

# Optional context of the studies, for readers who do not know them: STUDIES=<file.tsv>, one row per study with
# columns study (the genome prefix, e.g. MH), name, source (BioProject, article) and, in Spanish and English,
# what_es / what_en (what the study is) and samples_es / samples_en (samples and how they were assembled).
# Rows with study "note" are general notes shown under the table (text in what_es / what_en). Lines starting
# with # are comments. Returns NULL when STUDIES is not set.
read_studies <- function() {
  f <- Sys.getenv("STUDIES")
  if (!nzchar(f)) return(NULL)
  x <- read_tsv(f, show_col_types = FALSE, col_types = cols(.default = col_character()), comment = "#", na = character())
  need <- c("study", "name", "source", "what_es", "what_en", "samples_es", "samples_en")
  if (length(setdiff(need, names(x)))) stop("STUDIES: missing columns ", paste(setdiff(need, names(x)), collapse = ", "), call. = FALSE)
  x
}

# Collapsible block "Studies and samples" (closed at load; class rs, so "open/close all" leave it alone): one row per
# study with genomes in the report, the conditions of its samples when CONDITIONS is set, and the notes below.
studies_block <- function(st, genomes, cond) {
  if (is.null(st)) return(NULL)
  n_gen <- table(genomes$study)
  rows <- st %>% filter(study != "note", study %in% names(n_gen))
  miss <- setdiff(names(n_gen), rows$study)
  if (length(miss)) message("STUDIES: no row for ", paste(miss, collapse = ", "))
  notes <- st %>% filter(study == "note")
  cond_of <- function(s) {                      # "óxico: T1-D, T2-D" for the samples of study s in the report
    if (is.null(cond)) return(NULL)
    g <- genomes$genome[genomes$study == s]
    smp <- sub("^[^_]*_", "", sub("\\..*", "", g)); cc <- unname(cond$of[g])
    d <- distinct(tibble(smp, cc)) %>% arrange(smp)
    if (all(is.na(d$cc))) return(t2("sin condición", "no condition"))
    lev <- intersect(names(cond$colours), d$cc)
    tagList(lapply(lev, function(l) div(cond_chip(cond$colours[[l]]), strong(hent(l)), ": ", paste(d$smp[d$cc %in% l], collapse = ", "))),
            if (any(is.na(d$cc))) div(cond_chip(PAL$line), t2("sin dato: ", "none: "), paste(d$smp[is.na(d$cc)], collapse = ", ")))
  }
  heads <- list(c("Prefijo", "Prefix"), c("Estudio", "Study"), c("Qué es", "What it is"),
                c("Muestras y ensamblajes", "Samples and assemblies"),
                if (!is.null(cond)) c("Condición en los árboles", "Condition in the trees"),
                c("Genomas aquí", "Genomes here"))
  heads <- Filter(Negate(is.null), heads)
  tab <- tags$table(class = "res ctx",
    tags$thead(tags$tr(lapply(heads, function(h) tags$th(t2(h[1], h[2]))))),
    tags$tbody(lapply(seq_len(nrow(rows)), function(i) { r <- rows[i, ]
      tags$tr(tags$td(strong(hent(r$study))), tags$td(hent(r$name), if (nzchar(r$source)) div(class = "note", hent(r$source))),
              tags$td(t2(hent(r$what_es), hent(r$what_en))), tags$td(t2(hent(r$samples_es), hent(r$samples_en))),
              if (!is.null(cond)) tags$td(cond_of(r$study)), tags$td(as.integer(n_gen[[r$study]])))
    })))
  fold("rs", FALSE, t2("Estudios y muestras", "Studies and samples"),
       t2(sprintf("%d estudios: qué es cada uno, sus muestras y sus condiciones", nrow(rows)),
          sprintf("%d studies: what each one is, its samples and its conditions", nrow(rows))),
       tab, if (nrow(notes)) tags$ul(class = "note", lapply(seq_len(nrow(notes)), function(i) tags$li(t2(hent(notes$what_es[i]), hent(notes$what_en[i]))))))
}

# Tree coloured by condition: a point on every leaf and a strip column at xs (next to the matrix), with tooltip.
# tips: label, x, y of the leaves (from ggtree's data); w: strip width; top: height of the strip's title (NULL: none).
cond_layers <- function(tips, xs, w, cond, top = NULL) {
  d <- tips %>% mutate(c = unname(cond$of[label]), fill = ifelse(is.na(c), PAL$line, unname(cond$colours[c])),
                       tt = tt2(paste0(esc(label), "<br><b>Condici&oacute;n:</b> ", ent(coalesce(c, "sin dato"))),
                                paste0(esc(label), "<br><b>Condition:</b> ", ent(coalesce(c, "none")))))
  list(geom_point_interactive(data = d, aes(x = x, y = y, tooltip = tt, data_id = paste("cond", label)), fill = d$fill,
                              shape = 21, size = 2.6, colour = PAL$fg, stroke = 0.3, inherit.aes = FALSE),
       geom_tile_interactive(data = d, aes(x = xs, y = y, tooltip = tt, data_id = paste("cond", label)), fill = d$fill,
                             width = w * 0.9, height = 0.9, inherit.aes = FALSE),
       # sprintf in the figure and &oacute; in the tooltip: with R 4.1 on Windows a pasted accent comes out garbled
       if (!is.null(top)) annotate("text", x = xs, y = top, label = sprintf("Condition / condici%sn", "\u00f3"), angle = 90, hjust = 0, size = 2.9, colour = PAL$fg))
}

# Legend of the conditions, under the heading of every tree
cond_chip <- function(colour) span(style = paste0("display:inline-block;width:11px;height:11px;border-radius:2px;margin-right:3px;vertical-align:-1px;background:", colour), "")
cond_legend <- function(cond, genomes) {
  if (is.null(cond)) return(NULL)
  here <- cond$of[genomes]
  lev <- names(cond$colours)[names(cond$colours) %in% here]
  p(class = "note", t2("Condici\u00f3n (punto en cada hoja y franja junto a la matriz): ", "Condition (dot on every leaf and strip next to the matrix): "),
    lapply(lev, function(l) span(style = "white-space:nowrap;margin-right:8px", cond_chip(cond$colours[[l]]), hent(sprintf("%s (%d)", l, sum(here == l, na.rm = TRUE))))),
    if (any(is.na(here))) span(style = "white-space:nowrap", cond_chip(PAL$line), t2(sprintf("sin dato (%d)", sum(is.na(here))), sprintf("none (%d)", sum(is.na(here))))))
}

tooltip_css <- paste0("background:", PAL$surface, ";color:", PAL$fg, ";border:1px solid ", PAL$line,
                      ";padding:6px;font-size:12px;max-width:520px;font-family:'IBM Plex Sans',sans-serif;")

# Light and dark versions: the stylesheet uses one CSS variable per colour of PAL, and the dark version (class "dark"
# on <html>) only changes the variables. The figures stay on a light panel, so that their legend ("white: absent")
# holds in both. The choice is kept in localStorage; without one, the page follows the system.
DARK <- list(bg = "#141812", surface = "#1c2119", fg = "#e8ecdf", muted = "#9aa58f", line = "#323b2b",
             accent = "#b5c97a", accent_soft = "#2a3320", rust = "#e09068", rust_soft = "#3a271d")
theme_css <- function(css) {
  vars <- function(p) paste0("--", names(DARK), ":", unlist(p[names(DARK)]), collapse = ";")
  for (n in names(DARK)) css <- gsub(PAL[[n]], paste0("var(--", n, ")"), css, fixed = TRUE)
  # coloured words of the guide and the legends (inline styles) that are too dark on a dark page
  words <- c(setNames(c("#8aa04c", DARK$rust, DARK$muted), unlist(PAL[c("accent", "rust", "muted")])),
             setNames("#c39a7c", PAL$umber))
  paste(sprintf(":root{%s;color-scheme:light} html.dark{%s;color-scheme:dark}", vars(PAL), vars(DARK)), css,
        "html.dark .lang button.on{color:var(--bg)} html.dark .girafe_container_std,html.dark .girafe{border-radius:6px;overflow:hidden}",
        paste(sprintf("html.dark span[style^=\"color:%s\"]{color:%s !important}", names(words), words), collapse = " "))
}
theme_head <- function() tags$script(HTML("
(function(){ var t = null; try { t = localStorage.getItem('ecotypes_theme'); } catch(e) {}
  if (t ? t == 'dark' : matchMedia('(prefers-color-scheme:dark)').matches) document.documentElement.classList.add('dark'); })();
function setTheme(){ var d = document.documentElement.classList.toggle('dark');
  try { localStorage.setItem('ecotypes_theme', d ? 'dark' : 'light'); } catch(e) {} }"))

page_css <- function(extra = "") theme_css(paste(
  sprintf("body{font-family:'IBM Plex Sans',sans-serif;max-width:1150px;margin:auto;padding:10px;background:%s;color:%s}", PAL$bg, PAL$fg),
  "h1,h2{font-family:Literata,Georgia,serif;font-weight:600} select{font-size:15px}",
  sprintf(".guide{background:%s;border:1px solid %s;border-radius:6px;padding:8px 16px;margin-bottom:14px;line-height:1.45}", PAL$surface, PAL$line),
  sprintf(".guide h4{margin:12px 0 4px} .note{color:%s;font-size:13px} .warn{background:%s;padding:6px 10px;border-radius:4px}", PAL$muted, PAL$rust_soft),
  "body.es .en, body.en .es{display:none !important}",
  sprintf(".lang{float:right} .lang button{font-size:14px;padding:4px 10px;margin-left:4px;border:1px solid %s;background:%s;color:%s;border-radius:4px;cursor:pointer}", PAL$line, PAL$surface, PAL$fg),
  sprintf(".lang button.on{background:%s;color:white;border-color:%s}", PAL$accent, PAL$accent),
  sprintf("table.res{border-collapse:collapse;font-size:13px;margin:6px 0;background:%s} table.res th,table.res td{border-bottom:1px solid %s;padding:3px 6px;text-align:left;vertical-align:top}", PAL$surface, PAL$line),
  sprintf("table.res tbody tr{cursor:pointer} table.res tbody tr:hover{background:%s} table.res tr.boundary{background:%s}", PAL$accent_soft, PAL$rust_soft),
  # Collapsible blocks: details.vt = tables and secondary figures (the open/close all buttons act on them);
  # details.rs = the summary table at the top (open at load, left alone by those buttons)
  sprintf("details.vt,details.rs{background:%s;border:1px solid %s;border-radius:6px;padding:0 12px;margin:14px 0}", PAL$surface, PAL$line),
  sprintf("details.vt>summary,details.rs>summary{cursor:pointer;padding:9px 0} details.vt>summary::marker,details.rs>summary::marker{color:%s} details.vt>summary:hover .vh,details.rs>summary:hover .vh{color:%s}", PAL$accent, PAL$accent),
  sprintf("details.vt[open]>summary,details.rs[open]>summary{border-bottom:1px solid %s;margin-bottom:4px} details.vt table.res,details.rs table.res{width:100%%;margin:4px 0 10px}", PAL$line),
  ".vh{font-family:Literata,Georgia,serif;font-weight:600;font-size:17px}",
  sprintf("table.res.ctx tbody tr{cursor:default} table.res.ctx tbody tr:hover{background:inherit} table.res.ctx td{padding:6px 8px;line-height:1.4} table.res.ctx td div{margin:1px 0}"),
  sprintf(".vc{color:%s;font-size:13px;margin-left:10px}", PAL$muted),
  sprintf(".tg button{font-size:12px;padding:2px 8px;margin-left:4px;border:1px solid %s;background:%s;color:%s;border-radius:4px;cursor:pointer} .tg button:hover{border-color:%s}", PAL$line, PAL$surface, PAL$fg, PAL$accent),
  ".guide p,.guide li{text-align:justify;hyphens:auto} details.rs,details.vt{overflow-x:auto}",
  ".lang .bulb{padding:4px 7px;vertical-align:middle} .bulb svg{display:block;fill:none;stroke:currentColor;stroke-width:1.6;stroke-linecap:round;stroke-linejoin:round} .bulb .glass{fill:#f5c542} .bulb .rays{stroke:#c8890f} html.dark .bulb .glass{fill:none} html.dark .bulb .rays{display:none}",
  extra))

lang_buttons <- function() div(class = "lang",
  # light bulb: lit in the light version, off in the dark one
  tags$button(class = "bulb", type = "button", onclick = "setTheme()", title = "Light / dark", `aria-label` = "Light / dark", HTML('<svg viewBox="0 0 24 24" width="20" height="20" aria-hidden="true"><g class="rays"><path d="M12 1v1.6M3.6 4.6l1.2 1.1M20.4 4.6l-1.2 1.1M1.6 11.5h1.7M20.7 11.5h1.7"/></g><path class="glass" d="M12 5a6 6 0 0 0-3.8 10.6c.8.7 1.3 1.5 1.3 2.4h5c0-.9.5-1.7 1.3-2.4A6 6 0 0 0 12 5z"/><path d="M9.7 20.4h4.6M10.8 22.6h2.4"/></svg>')),
  tags$button(id = "b_es", onclick = "setLang('es')", "ES"), tags$button(id = "b_en", onclick = "setLang('en')", "EN"))

# Language switch (remembered in localStorage) and species menu: only the first species is shown at load
page_js <- function(extra = "") HTML(paste0("
function setLang(l){ document.body.classList.remove('es','en'); document.body.classList.add(l);
  document.getElementById('b_es').className = l=='es' ? 'on' : ''; document.getElementById('b_en').className = l=='en' ? 'on' : '';
  document.documentElement.lang = l; try { localStorage.setItem('ecotypes_lang', l); } catch(e) {} }
window.addEventListener('load', function(){
  var l = 'en'; try { l = localStorage.getItem('ecotypes_lang') || 'en'; } catch(e) {}
  setLang(l);
  setTimeout(function(){ document.querySelectorAll('.sp').forEach(function(e,i){ if(i>0) e.style.display='none'; }); }, 800); });
function setAll(o){ document.querySelectorAll('details.vt').forEach(function(d){ d.open = o; }); }
", extra))

# Collapsible block: title in the bar, and a short count so it can be read without opening it
fold <- function(cls, open, title, count, ...) tags$details(class = cls, open = if (open) NA else NULL,
  tags$summary(span(class = "vh", title), span(class = "vc", count, span(class = "vis"))), ...)
toggle_buttons <- function() span(class = "tg", tags$button(onclick = "setAll(true)", t2("Abrir todas", "Open all")),
                                  tags$button(onclick = "setAll(false)", t2("Cerrar todas", "Close all")))

species_menu <- function(species) tags$select(id = "selsp",
  onchange = "document.querySelectorAll('.sp').forEach(e=>e.style.display='none');document.getElementById(this.value).style.display='';window.dispatchEvent(new Event('resize'));document.getElementById('selsp').scrollIntoView();",
  lapply(seq_along(species), function(k) tags$option(value = paste0("sp", k), species[k])))
row_click <- function(k) sprintf("var s=document.getElementById('selsp');s.value='sp%d';s.onchange();", k)

# "MH:5;BB:3" -> "5 MH, 3 BB"
studies_text <- function(x) paste(sapply(strsplit(strsplit(x, ";")[[1]], ":"), function(p) paste(p[2], p[1])), collapse = ", ")

# One self-contained HTML file, so it can be sent and opened alone: the page is saved with its
# libraries in a temporary folder, then every <script src> and stylesheet <link> is replaced by the
# file's content (and url() files inside the CSS by data URIs). Nothing else of the page is touched
# (pandoc is not used: it reads the page as markdown and turns indented HTML into code blocks).
read_text <- function(f) paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
# replace the first occurrence of a literal string, by position (sub() would interpret backslashes in the replacement)
replace_once <- function(x, old, new) {
  i <- regexpr(old, x, fixed = TRUE)
  if (i < 0) return(x)
  paste0(substr(x, 1, i - 1), new, substr(x, i + nchar(old), nchar(x)))
}
inline_css_urls <- function(css, dir) {
  urls <- unique(regmatches(css, gregexpr("url\\(['\"]?[^)'\"]+['\"]?\\)", css))[[1]])
  for (u in urls) {
    f <- gsub("^url\\(['\"]?|['\"]?\\)$", "", u)
    if (grepl("^(data:|https?:|#)", f)) next
    p <- file.path(dir, sub("[?#].*$", "", f))
    if (!file.exists(p)) next
    mime <- switch(tolower(tools::file_ext(p)), woff = "font/woff", woff2 = "font/woff2", ttf = "font/ttf",
                   svg = "image/svg+xml", png = "image/png", gif = "image/gif", "application/octet-stream")
    data <- sprintf("url(data:%s;base64,%s)", mime, jsonlite::base64_enc(readBin(p, "raw", file.size(p))))
    while (grepl(u, css, fixed = TRUE)) css <- replace_once(css, u, data)
  }
  css
}
save_page <- function(page, out) {
  out <- normalizePath(out, mustWork = FALSE)
  tmpdir <- tempfile("ecotypes_page"); dir.create(tmpdir)
  tmp <- file.path(tmpdir, "page.html")
  save_html(page, tmp, libdir = file.path(tmpdir, "lib"))
  html <- read_text(tmp)
  scripts <- unique(regmatches(html, gregexpr("<script[^>]*\\ssrc=\"[^\"]+\"[^>]*>\\s*</script>", html))[[1]])
  for (s in scripts) {
    src <- sub(".*\\ssrc=\"([^\"]+)\".*", "\\1", s)
    f <- file.path(tmpdir, src)
    if (!file.exists(f)) stop("Missing ", f)
    js <- gsub("</script", "<\\/script", read_text(f), fixed = TRUE)
    html <- replace_once(html, s, paste0("<script>", js, "</script>"))
  }
  links <- unique(regmatches(html, gregexpr("<link[^>]*rel=\"stylesheet\"[^>]*/?>", html))[[1]])
  for (l in links) {
    href <- sub(".*\\shref=\"([^\"]+)\".*", "\\1", l)
    f <- file.path(tmpdir, href)
    if (!file.exists(f)) stop("Missing ", f)
    html <- replace_once(html, l, paste0("<style>", inline_css_urls(read_text(f), dirname(f)), "</style>"))
  }
  if (grepl("src=\"lib/|href=\"lib/", html)) stop("Some libraries were not inlined")
  con <- file(out, "wb"); writeBin(charToRaw(enc2utf8(html)), con); close(con)
  unlink(tmpdir, recursive = TRUE)
  unlink(paste0(sub("\\.html$", "", out), "_lib"), recursive = TRUE)
  cat(sprintf("Written %s (%.1f MB)\n", out, file.size(out) / 1e6))
}
