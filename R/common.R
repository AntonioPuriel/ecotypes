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
# Bilingual text: every sentence in two <span> (.es and .en); the ES/EN button changes the class of <body>
tt2 <- function(es, en) paste0("<span class='es'>", es, "</span><span class='en'>", en, "</span>")
t2 <- function(es, en) tagList(span(class = "es", es), span(class = "en", en))

tooltip_css <- paste0("background:", PAL$surface, ";color:", PAL$fg, ";border:1px solid ", PAL$line,
                      ";padding:6px;font-size:12px;max-width:520px;font-family:'IBM Plex Sans',sans-serif;")

page_css <- function(extra = "") paste(
  sprintf("body{font-family:'IBM Plex Sans',sans-serif;max-width:1150px;margin:auto;padding:10px;background:%s;color:%s}", PAL$bg, PAL$fg),
  "h1,h2{font-family:Literata,Georgia,serif;font-weight:600} select{font-size:15px}",
  sprintf(".guide{background:%s;border:1px solid %s;border-radius:6px;padding:8px 16px;margin-bottom:14px;line-height:1.45}", PAL$surface, PAL$line),
  sprintf(".guide h4{margin:12px 0 4px} .note{color:%s;font-size:13px} .warn{background:%s;padding:6px 10px;border-radius:4px}", PAL$muted, PAL$rust_soft),
  "body.es .en, body.en .es{display:none !important}",
  sprintf(".lang{float:right} .lang button{font-size:14px;padding:4px 10px;margin-left:4px;border:1px solid %s;background:%s;color:%s;border-radius:4px;cursor:pointer}", PAL$line, PAL$surface, PAL$fg),
  sprintf(".lang button.on{background:%s;color:white;border-color:%s}", PAL$accent, PAL$accent),
  sprintf("table.res{border-collapse:collapse;font-size:13px;margin:6px 0;background:%s} table.res th,table.res td{border-bottom:1px solid %s;padding:3px 8px;text-align:left;vertical-align:top}", PAL$surface, PAL$line),
  sprintf("table.res tbody tr{cursor:pointer} table.res tbody tr:hover{background:%s} table.res tr.boundary{background:%s}", PAL$accent_soft, PAL$rust_soft),
  extra)

lang_buttons <- function() div(class = "lang",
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
", extra))

species_menu <- function(species) tags$select(id = "selsp",
  onchange = "document.querySelectorAll('.sp').forEach(e=>e.style.display='none');document.getElementById(this.value).style.display='';window.dispatchEvent(new Event('resize'));document.getElementById('selsp').scrollIntoView();",
  lapply(seq_along(species), function(k) tags$option(value = paste0("sp", k), species[k])))
row_click <- function(k) sprintf("var s=document.getElementById('selsp');s.value='sp%d';s.onchange();", k)

# "MH:5;BB:3" -> "5 MH, 3 BB"
studies_text <- function(x) paste(sapply(strsplit(strsplit(x, ";")[[1]], ":"), function(p) paste(p[2], p[1])), collapse = ", ")

# One self-contained HTML file (scripts and styles inside), so it can be sent and opened alone.
# Needs pandoc (rmarkdown); without it, the page keeps its libraries in <name>_lib/ next to it.
save_page <- function(page, out) {
  out <- normalizePath(out, mustWork = FALSE)
  lib <- paste0(sub("\\.html$", "", out), "_lib")
  if (requireNamespace("rmarkdown", quietly = TRUE) && rmarkdown::pandoc_available()) {
    tmp <- tempfile(fileext = ".html")
    save_html(page, tmp, libdir = file.path(dirname(tmp), "ecotypes_lib"))
    rmarkdown::pandoc_self_contained_html(tmp, out)
    unlink(c(tmp, file.path(dirname(tmp), "ecotypes_lib")), recursive = TRUE)
    unlink(lib, recursive = TRUE)
  } else {
    warning("pandoc not found: the page needs the folder ", basename(lib), " next to it")
    save_html(page, out, libdir = lib)
  }
  cat(sprintf("Written %s (%.1f MB)\n", out, file.size(out) / 1e6))
}
