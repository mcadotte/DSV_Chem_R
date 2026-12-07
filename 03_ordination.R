# Community analyses ####
#### Metabolite PCA ####
### Setup and run PCAs

source("01_data_import.R")

AvgChem$ID<-paste(AvgChem$Site,AvgChem$Plot,sep="_")


com_tmp<-com2020[,c("ID","Pct","Species")]
com_mat<-sample2matrix(com_tmp)
#com_mat<-com_mat[,2:ncol(com_mat)]

##without DSV
com_mat_ND<-com_mat[,names(com_mat)!="VIRO"]


AvgChem<-AvgChem[AvgChem$ID!="U12_P07",]

#do PCA on chemicals
pca_c<-pca(AvgChem[,4:7],scale=TRUE)
summary(pca_c)
pca_c$CA





##add invasion and chemical PC axes to chem dat
AvgChem_inv<-AvgChem
VIRO<-com_mat$VIRO
names(VIRO)<-row.names(com_mat)
AvgChem_inv$DSV <- unname(VIRO[AvgChem_inv$ID])
AvgChem_inv$PC1<-pca_c$CA$u[,1]
AvgChem_inv$PC2<-pca_c$CA$u[,2]

#add habitat
AvgChem_inv$Habitat<-"Understory"
AvgChem_inv$Habitat[grep("M",AvgChem_inv$Site)]<-"Meadow"

chem_pca <- envfit(
  as.matrix(AvgChem_inv[, c("PC1", "PC2")]),
  as.data.frame(AvgChem_inv[, c("DSV", "Habitat")])
)
chem_pca

# Scale the fitted vector to the panel without changing its direction.
dsv_arrow <- as.data.frame(scores(chem_pca, display = "vectors")["DSV", , drop = FALSE]) |>
  mutate(across(everything(), ~ .x * 0.8 * min(
    max(abs(AvgChem_inv$PC1)), max(abs(AvgChem_inv$PC2))
  )))

chem_ord <- ggplot(AvgChem_inv, aes(x = PC1, y = PC2, colour = Habitat)) +
  stat_ellipse(aes(fill = Habitat), geom = "polygon", alpha = 0.15,
               linewidth = 0.8, show.legend = FALSE) +
  geom_point(size = 3) +
  geom_segment(data = dsv_arrow, aes(x = 0, y = 0, xend = PC1, yend = PC2),
    inherit.aes = FALSE, arrow = grid::arrow(length = grid::unit(0.25, "cm")),
    linewidth = 0.8) +
  geom_text(data = dsv_arrow, aes(x = PC1, y = PC2), label = "DSV",
            inherit.aes = FALSE, vjust = -0.5) +
  scale_colour_manual(aesthetics = c("colour", "fill"), values = habitat_colours) +
  coord_equal() +
  theme_minimal() +
  labs(x = "PC1", y = "PC2")

# ggsave("out/Chem_ord.pdf", plot = chem_ord, width = 7, height = 5)


#### DSV histogram ####
hst<-ggplot(as.data.frame(VIRO), aes(x = VIRO)) +
  geom_histogram(bins = 20, color = "black", fill = "#bd7217") +
  labs(x = expression(paste(italic("V.rossicum")," percent cover")), 
    y = "Frequency") +
  theme_minimal(base_size = 14)

# ggsave("out/DSV_hist.pdf", plot = hst, width = 7, height = 5)


#### RDA ####

com_mat_ND2<-com_mat_ND[match(AvgChem_inv$ID,row.names(com_mat_ND)),]

DSVRDA<-rda(com_mat_ND2~PC1+PC2+DSV+Habitat,data=AvgChem_inv)
anova(DSVRDA, by="term")
RsquareAdj(DSVRDA)
summary(DSVRDA)

#DSVRDA2<-rda(com_mat_ND2~Seco_PIA+Antofine+Dehydroantofine+
 #             Hydroxylated_PIA+DSV+Habitat,data=AvgChem_inv)
#anova(DSVRDA2, by="term")
#RsquareAdj(DSVRDA2)

sites <- scores(DSVRDA, display = "sites", scaling = 2) |>
  as.data.frame() |>
  mutate(Habitat = AvgChem_inv$Habitat)

vars <- scores(DSVRDA, display = "bp", scaling = 2) |>
  as.data.frame()

vars2 <- vars[c("PC1", "PC2","DSV"), , drop = FALSE]

mult <- ordiArrowMul(DSVRDA, display = "bp", scaling = 2)
vars2 <- vars2 * mult*2.5

com_ord<-ggplot(sites, aes(x = RDA1, y = RDA2, color = Habitat)) +
  geom_point(size = 3) +
  stat_ellipse(aes(fill = Habitat, group = Habitat),type = "norm",
  level = 0.95,geom = "polygon",alpha = 0.15,
  linewidth = 0.8,show.legend = FALSE) +
  geom_segment(data = vars2,aes(x = 0, y = 0, xend = RDA1, yend = RDA2),inherit.aes = FALSE,
     arrow = arrow(length = unit(0.25, "cm")),linewidth = 0.8) +
  geom_text(data = vars2, aes(x = RDA1, y = RDA2, 
      label = rownames(vars2)),inherit.aes = FALSE,hjust = 1.1, vjust = 1.1) +
  scale_colour_manual(aesthetics = c("colour", "fill"), values = habitat_colours) +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.05))) +
  scale_y_continuous(expand = expansion(mult = 0.05)) +
  theme_minimal() +
  labs(x = "RDA1", y = "RDA2")

# ggsave("out/Com_ord.pdf", plot = com_ord, width = 7, height = 5)
