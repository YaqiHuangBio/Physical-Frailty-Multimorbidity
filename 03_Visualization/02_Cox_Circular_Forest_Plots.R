

# ===============================================================================
#### Physical frailty and incident chronic diseases: circular forest plots
# Yaqi Huang, 2026
# ===============================================================================

library(dplyr)
library(ggplot2)
library(scales)
library(geomtextpath)
library(tibble)

data_dir <- file.path("results", "cox")
output_dir <- file.path("figures", "cox")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

res_all <- read.csv(file.path(data_dir, "All.Cox.PF.csv"), check.names = FALSE)
hr <- res_all[["HR (95%CI)"]]
res_all$HR <- as.numeric(sub(" .*", "", hr))
res_all$low <- as.numeric(sub(".*[(]([0-9.]+)-.*", "\\1", hr))
res_all$up <- as.numeric(sub(".*-([0-9.]+)[)]", "\\1", hr))

# Main Louvain partition. Clusters with fewer than 15 diseases are grouped as Others.
root <- read.csv(file.path("03_Visualization", "Disease_Patterns.csv"))
res_all <- left_join(res_all, root, by = "disease")
res_all$system <- factor(res_all$system,levels = c("Gastrointestinal","Neurological","Vascular-dermatologic",
                                                   "Renal-urinary","Ophthalmic","Respiratory","Metabolic",
                                                   "Soft tissue","Musculoskeletal joint","Cardiovascular",
                                                   "Dorsopathy","Haematologic","Hepatobiliary-pancreatic",
                                                   "Neurodegenerative","Psychiatric","Others"))
res_frail <- res_all[res_all$Situation=="Frail",]
res_pre <- res_all[res_all$Situation=="Prefrail",]

side <- 15
label_pt <- 12
system_pt <- 13

# Place labels inside the circle, avoiding points and confidence intervals.
inside_labels <- function(p, dat, heroes, axis_x, r_min, r_max) {
  g <- ggplot_build(p)
  xy <- function(x,y) {
    z <- g$layout$coord$transform(data.frame(x=x,y=y),g$layout$panel_params[[1]])
    cbind(z$x-.5,z$y-.5)*side*72
  }
  pts <- xy(dat$x_pos,dat$logHR)
  anchor <- xy(heroes$x_pos,heroes$logHR)
  radius <- sqrt(sum(xy(axis_x,r_max)^2))
  
  obs <- do.call(rbind,lapply(seq(0,1,length.out=9),function(f)
    xy(dat$x_pos,dat$loglow+f*(dat$logup-dat$loglow))))
  txt <- stringr::str_wrap(gsub("/", "/ ",heroes$clean_label),width=17)
  txt <- gsub("/ ", "/",txt)
  grid::pushViewport(grid::viewport(gp=grid::gpar(fontsize=label_pt,fontfamily="sans",lineheight=1)))
  on.exit(grid::popViewport())
  wh <- t(vapply(txt,function(t) {
    lines <- strsplit(t,"\n")[[1]]
    c(max(grid::convertWidth(grid::stringWidth(lines),"in",valueOnly=TRUE))*36+3,
      length(lines)*label_pt*.61+2)
  },numeric(2)))
  boxes <- matrix(numeric(),0,4)
  paths <- texts <- list()
  angles <- (0:39)*pi/20
  for(i in order(wh[,1]*wh[,2],decreasing=TRUE)) {
    x <- anchor[i,1]; y <- anchor[i,2]
    w <- wh[i,1]; h <- wh[i,2]
    
    t <- rep(angles,each=35)
    r <- rep(seq(8,280,8),times=length(angles))+
      pmin(w/pmax(abs(cos(t)),1e-6),h/pmax(abs(sin(t)),1e-6))
    X <- x+r*cos(t); Y <- y+r*sin(t)
    ok <- (abs(X)+w)^2+(abs(Y)+h)^2 < (radius-3)^2 &
      !(abs(X)<w+19 & Y+h>0) & sqrt(X^2+Y^2)>48
    for(j in seq_len(nrow(boxes)))
      ok <- ok & (abs(X-boxes[j,1])>w+boxes[j,3] | abs(Y-boxes[j,2])>h+boxes[j,4])
    ids <- which(ok)
    if(!length(ids)) stop("No space for ",txt[i],". Reduce label_pt.")
    scores <- vapply(ids,function(k) {
      hits <- function(m,pad) sum(abs(m[,1]-X[k])<w+pad & abs(m[,2]-Y[k])<h+pad)
      r[k]+hits(obs,1)*16+hits(pts,2)*120+hits(anchor,4)*10000
    },numeric(1))
    k <- ids[which.min(scores)]
    u <- X[k]; v <- Y[k]
    boxes <- rbind(boxes,c(u,v,w,h))
    end <- c(u+max(-w,min(w,x-u)),v+max(-h,min(h,y-v)))
    start <- c(x,y)+4*(end-c(x,y))/sqrt(sum((end-c(x,y))^2))
    npc <- function(z) .5+z/(side*72)
    paths[[length(paths)+1]] <- grid::segmentsGrob(npc(start[1]),npc(start[2]),npc(end[1]),npc(end[2]),
                                                   gp=grid::gpar(col="grey40",lwd=.65))
    texts[[length(texts)+1]] <- grid::textGrob(txt[i],npc(u),npc(v),
                                               gp=grid::gpar(fontsize=label_pt,lineheight=1,col="grey10",fontfamily="sans"))
  }
  do.call(grid::grobTree,c(paths,texts))
}

# Plot each frailty contrast separately.
draw_circle <- function(res_frail,group) {
  
  res_frail$p_bon <- res_frail$p_bonferroni
  res_frail <- res_frail %>%
    mutate(sig_status=case_when(p_bon<=0.05~"Bonferroni significant",
                                TRUE~"Non-significant"))
  disease_layout <- res_frail %>%
    group_by(system, disease) %>%
    summarise(
      HR_order = max(HR, na.rm = TRUE),
      case_order = max(case, na.rm = TRUE),
      p_bon_min = min(p_bon, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(
      system,
      desc(HR_order)
    )
  gap_size <- 3
  layout_split <- split(disease_layout, disease_layout$system, drop = TRUE)
  x_start <- 1
  layout_list <- list()
  for (i in seq_along(layout_split)) {
    tmp <- layout_split[[i]]
    n_i <- nrow(tmp)
    tmp$x <- seq(x_start, x_start + n_i - 1)
    layout_list[[i]] <- tmp
    x_start <- x_start + n_i + gap_size
  }
  disease_layout <- bind_rows(layout_list)
  axis_gap <- 28
  n_used   <- max(disease_layout$x)
  n_total  <- n_used + axis_gap
  res_frail <- res_frail %>%
    left_join(disease_layout, by = c("system", "disease")) %>%
    mutate(
      x_pos = x
    )
  res_frail <- res_frail %>%
    mutate(
      logHR_raw  = log(HR),
      loglow_raw = log(low),
      logup_raw  = log(up)
    )
  r_min <- log(if (group == "Frail") 0.8 else 0.85)
  r_max <- log(if(group=="Frail") 6 else 2)
  res_frail <- res_frail %>%
    mutate(
      logHR  = pmin(pmax(logHR_raw,  r_min), r_max),
      loglow = pmin(pmax(loglow_raw, r_min), r_max),
      logup  = pmin(pmax(logup_raw,  r_min), r_max),
      upper_trunc = logup_raw > r_max,
      lower_trunc = loglow_raw < r_min
    )
  
  system_df <- disease_layout %>%
    group_by(system) %>%
    summarise(
      xmin = min(x),
      xmax = max(x),
      .groups = "drop"
    ) %>%
    mutate(
      xmid = (xmin + xmax) / 2
    )
  hr_breaks <- if(group=="Frail") c(1,3,5) else c(1,1.5,2)
  hr_breaks_log <- log(hr_breaks)
  radial_span <- r_max - r_min
  disease_tick_y0 <- r_max + 0.006 * radial_span
  disease_tick_y1 <- r_max + 0.030 * radial_span
  system_bar_ymin <- r_max + 0.045 * radial_span
  system_bar_ymax <- r_max + 0.090 * radial_span
  system_label_y <- r_max + 0.150 * radial_span
  outer_limit    <- r_max + 0.205 * radial_span
  
  system_arc_df <- purrr::map_dfr(seq_len(nrow(system_df)),function(i) {
    a <- system_df[i,]
    nm <- as.character(a$system)
    parts <- switch(nm,
                    "Hepatobiliary-pancreatic"=c("Hepatobiliary-","pancreatic"),
                    "Musculoskeletal joint"=c("Musculoskeletal","joint"),
                    "Vascular-dermatologic"=c("Vascular-","dermatologic"),
                    nm)
    if(cos(2*pi*(a$xmid-.5+axis_gap/2)/n_total)<0) parts <- rev(parts)
    purrr::map_dfr(seq_along(parts),function(j)
      tibble(path_id=paste(i,j),system_label=parts[j],
             x=seq(a$xmin-.5,a$xmax+.5,length.out=150),
             y=system_label_y+if(length(parts)==1) 0 else c(.028,-.028)[j]*radial_span))
  })
  
  system_cols <- setNames(
    hue_pal(l = 65, c = 100)(length(levels(res_frail$system))),
    levels(res_frail$system)
  )
  target_diseases <- c(
    # Gastrointestinal
    "K11_IBS",
    
    # Neurological
    "G6_EPLEPSY",
    "I9_ICH",
    
    # Vascular-dermatologic
    "I9_PAD",
    
    # Renal-urinary
    "N14_ACUTERENFAIL",
    
    # Ophthalmic
    "H7_CATARACTSENILE",
    
    # Respiratory
    "J10_BRONCHIECTASIS",
    "IPF",
    
    # Metabolic
    "E4_DM2NOCOMP",
    
    # Soft tissue
    "M13_FIBROMYALGIA",
    
    # Musculoskeletal joint
    "M13_GOUT",
    
    # Cardiovascular
    "I9_HEARTFAIL",
    "I9_CARDMYO",
    
    # Dorsopathy
    #"M13_LOWBACKPAIN",
    
    # Haematologic
    #"E4_VIT_D_DEF",
    
    # Hepatobiliary-pancreatic
    "NAFLD",
    
    # Neurodegenerative
    "G6_ALZHEIMER",
    "G6_PARKINSON",
    
    # Psychiatric
    "F5_BIPO",
    
    # Others
    "M13_OSTEOPOROSIS"
  )
  
  res_frail <- res_frail %>%
    mutate(
      is_hero = if_else(disease %in% target_diseases, TRUE, FALSE),
      clean_label = case_when(
        # Gastrointestinal
        disease == "K11_CONSTIPATION" ~ "Constipation",
        disease == "K11_IBS" ~ "Irritable bowel syndrome",
        
        # Neurological
        disease == "G6_EPLEPSY" ~ "Epilepsy",
        disease == "I9_ICH" ~ "Intracerebral haemorrhage",
        
        # Vascular-dermatologic
        disease == "I9_PAD" ~ "Peripheral artery disease",
        disease == "I9_ABAORTANEUR" ~ "Abdominal aortic aneurysm",
        
        # Renal-urinary
        disease == "N14_ACUTERENFAIL" ~ "Acute renal failure",
        disease == "N14_DIALYSIS" ~ "Dialysis",
        
        # Ophthalmic
        disease == "H7_CATARACTSENILE" ~ "Cataract",
        
        # Respiratory
        disease == "COPD_HOSPITAL_MAIN" ~ "COPD",
        disease == "J10_BRONCHIECTASIS" ~ "Bronchiectasis",
        disease == "IPF" ~ "Idiopathic pulmonary fibrosis",
        
        # Metabolic
        disease == "E4_DM2NOCOMP" ~ "T2D",
        
        # Soft tissue
        disease == "M13_FIBROMYALGIA" ~ "Fibromyalgia",
        
        # Musculoskeletal joint
        disease == "M13_ARTHROSIS" ~ "Osteoarthritis",
        disease == "M13_GOUT" ~ "Gout",
        
        # Cardiovascular
        disease == "I9_HEARTFAIL" ~ "Heart failure",
        disease == "I9_MI_STRICT" ~ "Myocardial infarction",
        disease == "I9_CARDMYO" ~ "Cardiomyopathy",
        
        # Dorsopathy
        disease == "M13_LOWBACKPAIN" ~ "Low back pain",
        
        # Haematologic
        disease == "E4_VIT_D_DEF" ~ "Vitamin D deficiency",
        
        # Hepatobiliary-pancreatic
        disease == "NAFLD" ~ "Nonalcoholic fatty liver disease",
        
        # Neurodegenerative
        disease == "G6_ALZHEIMER" ~ "Alzheimer disease",
        disease == "G6_PARKINSON" ~ "Parkinson's disease",
        disease == "F5_DELIRIUM" ~ "Delirium",
        
        # Psychiatric
        disease == "KRA_PSY_SCHIZODEL_EXMORE" ~ "Schizophrenia/delusion",
        disease == "F5_BIPO" ~ "Bipolar affective disorder",
        
        # Others
        disease == "M13_OSTEOPOROSIS" ~ "Osteoporosis",
        disease == "M13_RHEUMA" ~ "Rheumatoid arthritis",
        
        TRUE ~ as.character(disease)
      )
    )
  
  res_frail_nonsig <- res_frail %>% filter(sig_status == "Non-significant")
  res_frail_sig    <- res_frail %>% filter(sig_status == "Bonferroni significant")
  res_frail_hero   <- res_frail %>% filter(is_hero == TRUE & sig_status == "Bonferroni significant")
  axis_x <- n_used + axis_gap / 2 + .5
  
  tick_df <- tibble(
    x = axis_x,
    y = hr_breaks_log,
    label = hr_breaks
  )
  p_frail_polished <- ggplot() +
    geom_hline(
      yintercept = hr_breaks_log,
      color = "grey92",
      linewidth = 0.22
    ) +
    geom_hline(
      yintercept = 0,
      color = "grey50",
      linewidth = 0.35,
      linetype = "dotted"
    ) +
    geom_linerange(
      data = res_frail_nonsig,
      aes(x = x_pos, ymin = loglow, ymax = logup),
      color = "grey80",
      linewidth = 0.15,
      alpha = 0.80
    ) +
    geom_point(
      data = res_frail_nonsig,
      aes(x = x_pos, y = logHR),
      color = "grey75",
      size = 0.40,
      alpha = 0.80
    ) +
    geom_linerange(
      data = res_frail_sig,
      aes(x = x_pos, ymin = loglow, ymax = logup, color = system),
      linewidth = 0.24,
      alpha = 0.75
    ) +
    geom_point(
      data = res_frail_sig,
      aes(x = x_pos, y = logHR, color = system),
      size = 0.78,
      alpha = 0.85
    ) +
    geom_point(
      data = res_frail_sig %>% filter(upper_trunc),
      aes(x = x_pos, y = r_max, color = system),
      shape = 17, size = 1.1, show.legend = FALSE
    ) +
    geom_rect(
      data = system_df,
      aes(xmin = xmin - 0.45, xmax = xmax + 0.45, ymin = system_bar_ymin, ymax = system_bar_ymax, fill = system),
      color = NA,
      alpha = 0.80
    ) +
    geom_segment(
      data = system_df,
      aes(x = xmin - 0.5, xend = xmin - 0.5, y = r_min, yend = system_bar_ymax),
      inherit.aes = FALSE,
      linewidth = 0.20,
      color = "grey85"
    ) +
    geom_segment(
      data = data.frame(x = axis_x),
      aes(x = x, xend = x, y = r_min, yend = r_max),
      inherit.aes = FALSE, linewidth = 0.65, color = "grey20"
    ) +
    geom_segment(
      data = tick_df,
      aes(x = x - 1.7, xend = x + 1.7, y = y, yend = y),
      inherit.aes = FALSE, linewidth = 0.40, color = "grey20"
    ) +
    geom_text(
      data = tick_df,
      aes(x = x + 3.2, y = y, label = label),
      inherit.aes = FALSE, size = 4.3, color = "grey15", hjust = 0
    ) +
    annotate(
      "text", x = axis_x, y = r_max + .07*radial_span, label = "HR",
      fontface = "bold", size = 4.6, color = "grey10"
    ) +
    geom_textpath(
      data = system_arc_df,
      aes(x = x, y = y, group = path_id, label = system_label, size = ifelse(system_label=="Neurodegenerative",10.5,system_pt)/2.845276),
      inherit.aes = FALSE, text_only = TRUE, upright = TRUE,
      hjust = 0.5, colour = "black",
      show.legend = FALSE
    ) +
    scale_size_identity() +
    coord_curvedpolar(
      start = pi * axis_gap/n_total,
      clip = "off"
    ) +
    scale_x_continuous(limits=c(.5,n_total+.5),expand=c(0,0))+
    scale_y_continuous(
      limits = c(r_min, outer_limit),
      breaks = NULL,
      expand = c(0, 0)
    ) +
    scale_fill_manual(values = system_cols, guide = "none") +
    scale_color_manual(values = system_cols, guide = "none") +
    theme_void() +
    theme(
      plot.margin = margin(0, 0, 0, 0, unit = "mm")
    ) +
    
    geom_point(data=res_frail_hero,aes(x_pos,logHR),shape=21,
               colour="black",fill="#D55E00",size=2.15,stroke=.42)
  message(group," labels: ",nrow(res_frail_hero),". Not labelled: ",
          paste(setdiff(target_diseases,res_frail_hero$disease),collapse=", "))
  file <- file.path(output_dir,paste0(group,".Circle.inside.pdf"))
  device <- if(capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  device(file,width=side,height=side)
  on.exit(dev.off())
  labels <- inside_labels(p_frail_polished,res_frail,res_frail_hero,axis_x,r_min,r_max)
  
  fig <- grid::grobTree(ggplotGrob(p_frail_polished),labels)
  grid::grid.newpage()
  grid::grid.draw(fig)
  fig
}
p_frail_polished <- draw_circle(res_frail,"Frail")
p_pre_polished <- draw_circle(res_pre,"Prefrail")

