##Figures

###Fig1D -------------------
Fig_1D <- read.csv("./Data for Figures/Fig_1D.csv")

Fig_1D %>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(., aes(x=Imaging_time, y= CFP, colour= as.factor(CellState))) +
  geom_jitter( size= 1, width=0.3, height=0.1, alpha=0.6, color = "Blue")+
  geom_boxplot(width=0.5,lwd=0.7,
               fill= "NA", color="black",
               outlier.colour= "NA", outlier.shape=16,
               outlier.size=2, notch= FALSE)+
  labs(x="Imaging time", y="Pixel intensity")+
  ylim(0, 3000)+
  ggtitle("Fig1D")+
  facet_grid(.~Seedling)+
  theme( plot.title = element_text(hjust=0.5))+
  theme(axis.text.x = element_text(color = "Black", size = 24, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 24, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 24, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 24, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14))


###Fig1E -------------
Fig_1E <- read.csv("./Data for Figures/Fig_1E.csv")
Fig_1E %>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(., aes(x=Imaging_time, y= RFP, colour= as.factor(CellState))) +
  geom_jitter( size= 1, width=0.3, height=0.1, alpha=0.6, color = "red")+
  geom_boxplot(width=0.5,lwd=0.7,
               fill= "NA", color="black",
               outlier.colour= "NA", outlier.shape=16,
               outlier.size=2, notch= FALSE)+
  labs(x="Imaging time", y="Pixel intensity")+
  ylim(0, 3000)+
  ggtitle("Fig1E")+
  facet_grid(.~Seedling)+
  theme( plot.title = element_text(hjust=0.5))+
  theme(axis.text.x = element_text(color = "Black", size = 24, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 24, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 24, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 24, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14))
###Fig1F-----------------
Fig_1F <- read.csv("./Data for Figures/Fig_1F.csv")
Fig_1F %>%
  mutate(Imaging_time.y= factor(Imaging_time.y, levels = c("Before", "4hrsafter", "24hrsafter")))%>%
  mutate(Condition= factor(Condition, levels = c("Control", "30minsHS", "1hHS", "2hHS"))) %>%
  mutate(Experiment = factor(Experiment, levels = paste0("EXP", 0:200)))%>%
  #group_by(Tissue, Channel, Line, Condition, Seedling)%>%
  ggplot(., aes(x=as.factor(Imaging_time.y), y= cv_pixel_intensity_per_seedling, colour= as.factor(Condition))) +
  scale_colour_manual(values = c("30minsHS" = "magenta","1hHS" = "blue","2hHS" = cbbPalette[2])) +
  geom_jitter( size= 3, width=0.1, height=0.0, alpha=0.6, )+
  stat_summary(aes(group = Condition), fun = mean, geom = "point", shape = 23, size = 5, fill = "black", color = "black") +  # Mean per condition
  ylab("Fig 1F")+
  xlab ("Imaging time")+
  ylim(0,2)+ 
  ggtitle ("FIG 1F")+
  facet_grid(.~Condition)+
  theme( plot.title = element_text(hjust=0.5))+
  theme(legend.position="right")+
  theme(axis.text.x = element_text(color = "Black", size = 11, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 11, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 14, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 14, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14))

###Fig1G-----------------
Fig_1G <- read.csv("./Data for Figures/Fig_1G.csv")
Fig_1G %>%  
  mutate(Imaging_time.y= factor(Imaging_time.y, levels = c("Before", "4hrsafter", "24hrsafter")))%>%
  mutate(Condition= factor(Condition, levels = c("Control", "30minsHS", "1hHS", "2hHS"))) %>%
  mutate(Experiment = factor(Experiment, levels = paste0("EXP", 0:200)))%>%
  #group_by(Tissue, Channel, Line, Condition, Seedling)%>%
  ggplot(., aes(x=as.factor(Imaging_time.y), y= cv_pixel_intensity_per_seedling, colour= as.factor(Condition))) +
  scale_colour_manual(values = c("30minsHS" = "magenta","1hHS" = "blue","2hHS" = cbbPalette[2])) +
  geom_jitter( size= 3, width=0.1, height=0.0, alpha=0.6, )+
  stat_summary(aes(group = Condition), fun = mean, geom = "point", shape = 23, size = 5, fill = "black", color = "black") +  # Mean per condition
  ylab("Cv across nuclei")+
  xlab ("Imaging time")+
  ylim(0,2)+ 
  ggtitle ("FIG 1G ")+
  facet_grid(.~Condition)+
  theme( plot.title = element_text(hjust=0.5))+
  theme(legend.position="right")+
  theme(axis.text.x = element_text(color = "Black", size = 11, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 11, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 14, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 14, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14))

###Fig1H-----------------
Fig_1H <- read.csv("./Data for Figures/Fig_1H.csv")
Fig_1H %>%
  mutate(Imaging_time.y= factor(Imaging_time.y, levels = c("Before", "4hrsafter", "24hrsafter")))%>%
  mutate(Condition= factor(Condition, levels = c("Control", "30minsHS", "1hHS", "2hHS"))) %>%
  mutate(Experiment = factor(Experiment, levels = paste0("EXP", 0:200)))%>%
  ggplot(., aes(x=as.factor(Imaging_time.y), y= fold_change, colour= as.factor(Condition), group=interaction(Seedling, Imaging_time.y))) +
  scale_colour_manual(values = c("30minsHS" = "magenta","1hHS" = "blue","2hHS" = cbbPalette[2])) +
  geom_jitter( size= 3, width=0.3, height=0.0, alpha=0.6)+
  stat_summary(aes(group = Condition), fun = mean, geom = "point", shape = 23, size = 5, fill = "black", color = "black") +  # Mean per condition
  ylab("fold change in mean pixel intensity per seedling")+
  xlab ("Imaging time")+
  scale_y_continuous(limits = c(0, 110),
                     breaks = seq(0, 90, by = 30))+
  ggtitle ("Fig 1H")+
  facet_grid(.~Condition)+
  theme( plot.title = element_text(hjust=0.5))+
  theme(legend.position="right")+
  theme(axis.text.x = element_text(color = "Black", size = 11, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 11, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 14, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 14, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14))

###Fig1I-----------------
Fig_1I <- read.csv("./Data for Figures/Fig_1I.csv")
Fig_1I %>%  
  mutate(Imaging_time.y= factor(Imaging_time.y, levels = c("Before", "4hrsafter", "24hrsafter")))%>%
  mutate(Condition= factor(Condition, levels = c("Control", "30minsHS", "1hHS", "2hHS"))) %>%
  mutate(Experiment = factor(Experiment, levels = paste0("EXP", 0:200)))%>%
  ggplot(., aes(x=as.factor(Imaging_time.y), y= fold_change, colour= as.factor(Condition), group=interaction(Seedling, Imaging_time.y))) +
  scale_colour_manual(values = c("30minsHS" = "magenta","1hHS" = "blue","2hHS" = cbbPalette[2])) +
  geom_jitter( size= 3, width=0.3, height=0.0, alpha=0.6)+
  stat_summary(aes(group = Condition), fun = mean, geom = "point", shape = 23, size = 5, fill = "black", color = "black") +  # Mean per condition
  ylab("Fig 1I")+
  xlab ("Imaging time")+
  scale_y_continuous(limits = c(0, 100),
                     breaks = seq(0, 90, by = 30))+
  ggtitle ("Root, all experiments, fold change, 1-1, CFP")+
  facet_grid(.~Condition)+
  theme( plot.title = element_text(hjust=0.5))+
  theme(legend.position="right")+
  theme(axis.text.x = element_text(color = "Black", size = 11, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 11, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 14, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 14, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14))

###Fig2C-----------------
Fig_2C <- read.csv("./Data for Figures/Fig_2C.csv")
Fig_2C_RValue <- read.csv("./Data for Figures/Fig_2C_RValue.csv")
Fig_2C %>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(aes(x = mTurq, y = YFP, colour = as.factor(Experiment))) +
  geom_jitter(size = 10, width = 0.3, height = 0.1, alpha = 0.5, color = "blue") +
  scale_fill_manual(values = cbbPalette) +
  labs(x = "mTurq", y = "YFP") +
  ggtitle("Fig 2C")+
  geom_text(
    data = Fig_2C_RValue, inherit.aes = FALSE,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.5, size = 5, color = "black") +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(color = "Black", size = 24, angle = 90,
                               hjust = .5, vjust = .5),
    axis.text.y = element_text(color = "Black", size = 24),
    axis.title.x = element_text(color = "Black", size = 24),
    axis.title.y = element_text(color = "Black", size = 24),
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(fill = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    legend.key = element_rect(colour = "grey20"),
    strip.text = element_text(colour = "grey20"),
    text = element_text(size = 14))




###Fig2D-----------------
Fig_2D <- read.csv("./Data for Figures/Fig_2D.csv")
Fig_2D_RValue <- read.csv("./Data for Figures/Fig_2D_RValue.csv")
Fig_2D %>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(aes(x = mTurq, y = RFP, colour = as.factor(Experiment))) +
  geom_jitter(size = 10, width = 0.3, height = 0.1, alpha = 0.5, color = "blue") +
  scale_fill_manual(values = cbbPalette) +
  xlim(0, 3000)+
  ylim(0, 3000)+
  labs(x = "mTurq", y = "RFP") +
  ggtitle("Fig 2D")+
  geom_text(
    data = Fig_2D_RValue, inherit.aes = FALSE,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.5, size = 5, color = "black") +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(color = "Black", size = 24, angle = 90,
                               hjust = .5, vjust = .5),
    axis.text.y = element_text(color = "Black", size = 24),
    axis.title.x = element_text(color = "Black", size = 24),
    axis.title.y = element_text(color = "Black", size = 24),
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(fill = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    legend.key = element_rect(colour = "grey20"),
    strip.text = element_text(colour = "grey20"),
    text = element_text(size = 14))

###Fig2E-----------------
Fig_2E <- read.csv("./Data for Figures/Fig_2E.csv")
Fig_2E_RValue <- read.csv("./Data for Figures/Fig_2E_RValue.csv")
Fig_2E %>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(aes(x = YFP, y = RFP, colour = as.factor(Experiment))) +
  geom_jitter(size = 10, width = 0.3, height = 0.1, alpha = 0.5, color = "blue") +
  scale_fill_manual(values = cbbPalette) +
  xlim(0, 3000)+
  ylim(0, 3000)+
  labs(x = "YFP", y = "RFP") +
  ggtitle("Fig 2E")+
  geom_text(
    data = Fig_2E_RValue, inherit.aes = FALSE,
    aes(x = Inf, y = Inf, label = label),
    hjust = 1.1, vjust = 1.5, size = 5, color = "black") +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(color = "Black", size = 24, angle = 90,
                               hjust = .5, vjust = .5),
    axis.text.y = element_text(color = "Black", size = 24),
    axis.title.x = element_text(color = "Black", size = 24),
    axis.title.y = element_text(color = "Black", size = 24),
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(fill = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    legend.key = element_rect(colour = "grey20"),
    strip.text = element_text(colour = "grey20"),
    text = element_text(size = 14))
###Fig2F-----------------
Fig_2F <- read.csv("./Data for Figures/Fig_2F.csv")
  Fig_2F%>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(aes(x = Imaging_time, y = R)) +
    geom_jitter(aes(group = Comparison, colour = Comparison, shape = Comparison),
                size = 12, width = 0.15, alpha = 0.6) +
    scale_colour_manual(values = c("mTurq vs YFP" = cbbPalette[6],
                                   "mTurq vs RFP" = cbbPalette[8],
                                   "YFP vs RFP"   = cbbPalette[8])) +
    stat_summary(aes(group = Comparison, shape = Comparison),
                 fun = mean,
                 geom = "point",
                 size = 15,
                 color = "black") +
    scale_shape_manual(values = c("mTurq vs YFP" = 16,   # circle
                                  "mTurq vs RFP" = 17,   # triangle
                                  "YFP vs RFP"   = 15)) + # square
    labs(x = "Imaging time", y = "Pearson correlation (R)") +
    scale_y_continuous(limits = c(-0.5, 1),breaks = seq(-0.5, 1, by = 0.5)) +
  ggtitle("2F")+
  theme(legend.position="NA")+
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(color = "Black", size = 24, angle = 90,
                               hjust = .5, vjust = .5),
    axis.text.y = element_text(color = "Black", size = 24),
    axis.title.x = element_text(color = "Black", size = 24),
    axis.title.y = element_text(color = "Black", size = 24),
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(fill = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    legend.key = element_rect(colour = "grey20"),
    strip.text = element_text(colour = "grey20"),
    text = element_text(size = 14))
  
##Fig4D-------------------  
  Fig_4D <- read.csv("./Data for Figures/Fig_4D.csv")  
  Fig_4D %>%
    mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
    mutate(Background= factor(Background, levels = c("WT", "hsfA2", "QK43",  "hsfB1hsfB2b"))) %>%
    ggplot(aes(x = Imaging_time, y = CFP, colour = Background)) +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.4, dodge.width = 0.9),
                alpha = 0.2, size = 4.5) +
    geom_boxplot(width = 0.6, position = position_dodge(width = 0.9),
                 alpha = 0.3, outlier.shape = NA) +
    scale_colour_manual(values = c("WT" = "blue", "hsfA2" = "magenta",
                                   "QK43" = cbbPalette[5], "hsfB1hsfB2b" = cbbPalette[4])) +
    ylim(0, 1000) +
    labs(x = "Measurement timepoint", y = "Mean pHSP70 reporter
  intensity per nucleus (a.u.)") +
    theme( plot.title = element_text(hjust=0.5))+
    theme(axis.text.x = element_text(color = "Black", size = 16, angle = 0, hjust = .5, vjust = .5, face = "plain"),
          axis.text.y = element_text(color = "Black", size = 16, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
          axis.title.x = element_text(color = "Black", size = 20, angle = 0, hjust = .5, vjust = 0, face = "plain"),
          axis.title.y = element_text(color = "Black", size = 20, angle = 90, hjust = .5, vjust = .5, face = "plain"),
          panel.background = element_rect(fill = "NA"),
          plot.title = element_text(colour = "Black"),
          plot.background = element_rect(fill="NA"),
          panel.grid.minor = element_line(colour = "NA"),
          panel.grid.major = element_line(colour = "NA"),
          legend.key = element_rect(colour = "grey20"),
          strip.text =element_text(size = 24,colour="grey20"),
          text = element_text(size=14))
  
  
##Fig4F-------------------  
  Fig_4F <- read.csv("./Data for Figures/Fig_4F.csv")  
  Fig_4F %>%
    filter(Imaging_time.y == "4hrsafter") %>%
    mutate(Imaging_time.y= factor(Imaging_time.y, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
    mutate(Background= factor(Background, levels = c("WT", "hsfA2", "QK43",  "hsfB1hsfB2b"))) %>%
    ggplot(aes(x = Imaging_time.y, y = cv_pixel_intensity_per_seedling, colour = Background)) +
    geom_jitter(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.4),alpha = 0.2, size = 7) +
    stat_summary(aes(group = Background ), fun = mean, geom = "point", position = position_jitterdodge(jitter.width = 0, dodge.width = 0.4),shape = 23, size = 8, fill = "black") +  # Mean per condition
    scale_colour_manual(values = c("WT" = "blue", "hsfA2" = "magenta","QK43" = cbbPalette[5], "hsfB1hsfB2b" = cbbPalette[4])) +
    ylim(0, 1.5) +
    scale_y_continuous(limits = c(0, 1.5),breaks = seq(0, 1.6, by = 0.5)) + 
    labs(x = "Measurement timepoint", y = "CV of pHSP70 
       reporter intensity") +
    theme( plot.title = element_text(hjust=0.5))+
    theme(axis.text.x = element_text(color = "Black", size = 16, angle = 0, hjust = .5, vjust = .5, face = "plain"),
          axis.text.y = element_text(color = "Black", size = 16, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
          axis.title.x = element_text(color = "Black", size = 20, angle = 0, hjust = .5, vjust = 0, face = "plain"),
          axis.title.y = element_text(color = "Black", size = 20, angle = 90, hjust = .5, vjust = .5, face = "plain"),
          panel.background = element_rect(fill = "NA"),
          plot.title = element_text(colour = "Black"),
          plot.background = element_rect(fill="NA"),
          panel.grid.minor = element_line(colour = "NA"),
          panel.grid.major = element_line(colour = "NA"),
          legend.key = element_rect(colour = "grey20"),
          strip.text =element_text(size = 24,colour="grey20"),
          text = element_text(size=14))

###Fig5C-----------------
  Fig_5C <- read.csv("./Data for Figures/Fig_5C.csv")
  Fig_5C%>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(aes(x = Imaging_time, y = R)) +
  geom_jitter(aes(group = Comparison, colour = Comparison, shape = Comparison),
              size = 12, width = 0.15, alpha = 0.6) +
  scale_colour_manual(values = c("mTurq vs YFP" = cbbPalette[6],
                                 "mTurq vs RFP" = cbbPalette[8],
                                 "YFP vs RFP"   = cbbPalette[8])) +
  stat_summary(aes(group = Comparison, shape = Comparison),
               fun = mean,
               geom = "point",
               size = 15,
               color = "black") +
  scale_shape_manual(values = c("mTurq vs YFP" = 16,   # circle
                                "mTurq vs RFP" = 17,   # triangle
                                "YFP vs RFP"   = 15)) + # square
  labs(x = "Imaging time", y = "Pearson correlation (R)") +
  scale_y_continuous(limits = c(-0.25, 1),breaks = seq(-0.25, 1, by = 0.25)) +
  ggtitle("Fig_5C")+
  theme(legend.position = "bottom" )+
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(color = "Black", size = 24, angle = 0,
                               hjust = .5, vjust = .5),
    axis.text.y = element_text(color = "Black", size = 24),
    axis.title.x = element_text(color = "Black", size = 24),
    axis.title.y = element_text(color = "Black", size = 24),
    panel.background = element_rect(fill = NA),
    plot.background = element_rect(fill = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    strip.text = element_text(colour = "grey20"),
    text = element_text(size = 14))

###Fig5E-----------------
Fig_5E <- read.csv("./Data for Figures/Fig_5E.csv")
Fig_5E %>%
  mutate(Imaging_time= factor(Imaging_time, levels = c("Before", "4hrsafter", "24hrsafter"))) %>%
  ggplot(., aes(x=Imaging_time, y= CFP, colour= as.factor(Background))) +
  scale_colour_manual(values = c("WT" = "blue", "hsfA2" = "magenta")) +
  geom_jitter( size= 1, width=0.3, height=0.1, alpha=0.6)+
  geom_boxplot(width=0.5,lwd=0.7,
               fill= "NA", color="black",
               outlier.colour= "NA", outlier.shape=16,
               outlier.size=2, notch= FALSE)+
  #scale_fill_manual(values = cbbPalette)+   #this is for colorblind friendly
  #stat_summary(fun = median, geom = "line", aes(group= 1), col = "red")+ #to take a line
  #geom_point(size=3)+
  labs(x="Imaging time", y=" Pixel intensity")+
  ylim(0, 2000)+
  ggtitle("5E")+
  facet_grid(Background~Seedling)+
  theme( plot.title = element_text(hjust=0.5))+
  theme(axis.text.x = element_text(color = "Black", size = 11, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 11, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 14, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 14, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14))

###Fig5F-----------------
Fig_5F <- read.csv("./Data for Figures/Fig_5F.csv")
Fig_5F %>%
  mutate(Imaging_time.y= factor(Imaging_time.y, levels = c("Before", "4hrsafter", "24hrsafter")))%>%
  mutate(Condition= factor(Condition, levels = c("Control", "30minsHS", "1hHS", "2hHS"))) %>%
  ggplot(., aes(x=  cv_pixel_intensity_per_seedling, y= mean_pixel_intensity_per_seedling, colour= as.factor(Background))) +
  scale_colour_manual(values = c("WT" = "blue", "hsfA2" = "magenta")) +
  geom_jitter( size= 4, width=0, height=0.0, alpha=0.6)+
  ylab("mean_pixel_intensity_per_seedling")+
  xlab ("cv_pixel_intensity_per_seedling")+
  #ylim(0, 10)+
  xlim(0, 2)+
  ggtitle (" 5F")+
  theme( plot.title = element_text(hjust=0.5))+
  theme(legend.position="right")+
  facet_grid( Condition~Imaging_time.y  )+
  theme(axis.text.x = element_text(color = "Black", size = 16, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        axis.text.y = element_text(color = "Black", size = 16, angle = 0, hjust = 1, vjust = 0, face = "plain"),  
        axis.title.x = element_text(color = "Black", size = 18, angle = 0, hjust = .5, vjust = 0, face = "plain"),
        axis.title.y = element_text(color = "Black", size = 18, angle = 90, hjust = .5, vjust = .5, face = "plain"),
        panel.background = element_rect(fill = "NA"),
        plot.title = element_text(colour = "Black"),
        plot.background = element_rect(fill="NA"),
        panel.grid.minor = element_line(colour = "NA"),
        panel.grid.major = element_line(colour = "NA"),
        legend.key = element_rect(colour = "grey20"),
        strip.text =element_text(colour="grey20"),
        text = element_text(size=14),
        legend.key.size = unit(1, "cm"),   # make keys bigger
        legend.text = element_text(size = 20),  # make labels bigger
        legend.title = element_text(size = 20))












