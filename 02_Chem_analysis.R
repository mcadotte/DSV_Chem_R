### Analyses for:
### Soil accumulation of invasive plant alkaloids scales with invader density 
### and is associated with plant community composition shifts across an 
### invasion gradient
### code by Andrew Le & Marc Cadotte
### Dec 2026

source("01_data_import.R")


# Linear Model: Allelochemical and DSV Abundance 2020 ####

#### Chemical correlation matrix ####


##below will plot correlation matrix for chemicals
#colour palette set in 01

habitat_cor_panel <- function(data, mapping, ...) {
  habitat <- rlang::eval_tidy(mapping$colour, data)
  keep <- complete.cases(rlang::eval_tidy(mapping$x, data),
    rlang::eval_tidy(mapping$y, data),habitat)
  # Match GGally's order for the habitat-specific correlation labels.
  habitats <- levels(factor(habitat[keep]))
  ggally_cor(data, mapping, ...,title_args = list(size = 4),
    group_args = list(colour = unname(habitat_colours[habitats]), size = 2.7))
}

chem_cor <- ggpairs(Complete1B,aes(colour = Habitat),
  columns = c("Seco_PIA", "Antofine", "Dehydroantofine", "Hydroxylated_PIA"),
  upper = list(continuous = habitat_cor_panel),
  diag = list(continuous = GGally::wrap("densityDiag", alpha = 0.7)),
  lower = list(continuous = GGally::wrap("points", alpha = 0.7)))  +
  scale_colour_manual(aesthetics = c("colour", "fill"),
    limits = names(habitat_colours),values = habitat_colours) +
  theme_minimal() +
  theme(strip.text = element_text(size = 11, face = "bold"),
        panel.spacing = grid::unit(1.2, "lines"))


# ggsave("out/Chem_cor.pdf", plot = chem_cor, width = 7, height = 5)

#### Scatterplots ####
chem_lins<-ggplot(LongComplete, aes(x=log(Pct+1),y=Conc,
           group=Chemical, colour=Habitat)) +
  geom_point(alpha=0.7,size=2) +
  facet_grid(Chemical~Habitat) + 
  geom_smooth(method=lm,se=TRUE) +
  theme_bw()+
  theme(legend.position = "none")+
  scale_colour_manual(values = habitat_colours) +
  xlab(expression(paste("Percent ",italic("V.rossicum")))) +
  ylab("Relative Concentration (log(Pct+1))")+
  theme(strip.text = element_text(size = 7.5, face = "bold"),
        panel.spacing = grid::unit(1.2, "lines"))

# ggsave("out/Chem_lins.pdf", plot = chem_lins, width = 6, height = 5.5)

#### Boxplots ####
#summary stats
LongComplete |>
  group_by(Chemical) |>
  summarise(n = sum(!is.na(Conc)),mean_Conc = mean(Conc, na.rm = TRUE),
    min_Conc = min(Conc, na.rm = TRUE),max_Conc = max(Conc, na.rm = TRUE),
    range_Conc = max_Conc - min_Conc,.groups = "drop")

out_hab<-list()
chems<-unique(LongComplete$Chemical)

for(i in 1:length(chems)){
  tmp<-LongComplete[LongComplete$Chemical==chems[i],]
  out_hab[[i]]<-summary(lm(Conc~Habitat,data=tmp))
}
names(out_hab)<-chems
out_hab

sig_labels <- data.frame(Chemical = c("Seco_PIA","Antofine","Dehydroantofine",
    "Hydroxylated_PIA"),label = c("P = 0.08","P < 0.05",
    "NS","P < 0.05"))

chem_box<-ggplot(aes(x=Habitat,y=Conc,fill=Habitat),data=LongComplete) +
  geom_boxplot() +
  facet_grid(~Chemical)+
  theme_bw()+
  scale_fill_manual(values = habitat_colours) +
  theme(legend.position = "none")+
  ylab("Relative Concentration")+
  geom_text(data = sig_labels,aes(x = Inf, y = Inf, label = label),
    hjust = 1.1,vjust = 1.3,size = 4,fontface = "italic",
    inherit.aes = FALSE)+
  theme(strip.text = element_text(size = 7.5, face = "bold"),
        panel.spacing = grid::unit(1.2, "lines"))

# ggsave("out/Chem_box.pdf", plot = chem_box, width = 7, height = 4)

#### linear models by habitat ####
#Understory + Antofine
antofinedfU<-LongComplete %>% filter(Habitat=="Understory" & Chemical=="Antofine")
antofinelmerU<-lmer(Conc~Pct+(1|Site),data=antofinedfU)
summary(antofinelmerU)
anova(antofinelmerU)
r.squaredGLMM(antofinelmerU)

#Meadow + Antofine
antofinedfM<-LongComplete %>% filter(Habitat=="Meadow"&Chemical=="Antofine")
antofinelmerM<-lmer(Conc~Pct+(1|Site),data=antofinedfM)
summary(antofinelmerM)
anova(antofinelmerM)
r.squaredGLMM(antofinelmerM)

#Understory + Seco_PIA
septicinedfU<-LongComplete %>% filter(Habitat=="Understory"&Chemical=="Seco_PIA")
septicinelmerU<-lmer(Conc~Pct+(1|Site),data=septicinedfU)
summary(septicinelmerU)
anova(septicinelmerU)
r.squaredGLMM(septicinelmerU)

#Meadow + Seco_PIA
septicinedfM<-LongComplete %>% filter(Habitat=="Meadow"&Chemical=="Seco_PIA")
septicinelmerM<-lmer(Conc~Pct+(1|Site),data=septicinedfM)
summary(septicinelmerM)
anova(septicinelmerM)
r.squaredGLMM(septicinelmerM)

#Understory + Dehydroantofine
deantofinedfU<-LongComplete %>% filter(Habitat=="Understory"&Chemical=="Dehydroantofine")
dehydroantofinelmerU<-lmer(Conc~Pct+(1|Site),data=deantofinedfU)
summary(dehydroantofinelmerU)
anova(dehydroantofinelmerU)
r.squaredGLMM(dehydroantofinelmerU)

#Meadow + Dehydroantofine
deantofinedfM<-LongComplete %>% filter(Habitat=="Meadow"&Chemical=="Dehydroantofine")
dehydroantofinelmerM<-lmer(Conc~Pct+(1|Site),data=deantofinedfM)
summary(dehydroantofinelmerM)
anova(dehydroantofinelmerM)
r.squaredGLMM(dehydroantofinelmerM)

#Understory + Hydroxylated_PIA 
tylodfU<-LongComplete %>% filter(Habitat=="Understory"&Chemical=="Hydroxylated_PIA")
tylolmerU<-lmer(Conc~Pct+(1|Site),data=tylodfU)
summary(tylolmerU)
anova(tylolmerU)
r.squaredGLMM(tylolmerU)

#Meadow + Hydroxylated_PIA
tylodfM<-LongComplete %>% filter(Habitat=="Meadow"&Chemical=="Hydroxylated_PIA")
tylolmerM<-lmer(Conc~Pct+(1|Site),data=tylodfM)
summary(tylolmerM)
anova(tylolmerM)
r.squaredGLMM(tylolmerM)

#### Full models ####

#ANOVA 
Flmer<-lmer(Conc~Pct+Habitat+Chemical+(1|Site),data=LongComplete)
summary(Flmer)
anova(Flmer)

#Comparing other three chemicals + habitat to antofine concentrations
summary(aov(Antofine~Dehydroantofine+Seco_PIA+Hydroxylated_PIA+Habitat,data=Complete1B))

#Interaction effect
Mod1<-lmer(Conc~Pct*Habitat*Chemical+(1|Site),data=LongComplete)
anova(Mod1)

#chemical [] differ between chemical type while fixing for habitat, not averaging across habitat
E1<-emmeans::emmeans(Mod1,~Habitat|Chemical,adjust="tukey")
E1 %>% pairs()
#chemical [] across habitats, mean comparisons
E2<-emmeans::emmeans(Mod1,~Chemical|Habitat,adjust="tukey")
E2 %>% pairs()

emmeans::emtrends(Mod1,pairwise~Chemical,var="Pct")

#average amounts and range of each chemical

# Nutrient plots ####

NutGraph<-ggplot(aes(x=Habitat,y=Conc,fill=Habitat),data=LongNutrient_1)+
  geom_boxplot()+facet_grid(~Chemical)+
  ylab("Concentration (ug/g)")+
  xlab("")+
  scale_fill_manual(values = habitat_colours) +
  theme_bw()+
  theme(legend.position = "none")+
  theme(axis.title.y = element_text(size = 10))

pHGraph<-ggplot(aes(x=Habitat,y=pH,fill=Habitat),data=LongNutrient_1)+
  geom_boxplot()+xlab("")+
  facet_grid(. ~ "pH")+
  scale_fill_manual(values = habitat_colours) +
  theme_bw()+
  theme(legend.position = "none")+
  theme(axis.title.y = element_text(size = 10))
        
MoistGraph<-ggplot(aes(x=Habitat,y=Moisture,fill=Habitat),data=LongNutrient_1)+
  geom_boxplot()+xlab("")+
  facet_grid(. ~ "Moisture")+
  scale_fill_manual(values = habitat_colours) +
  theme_bw()+
  theme(legend.position = "none")+
  theme(axis.title.y = element_text(size = 10))

nuts<-(NutGraph)/(pHGraph+MoistGraph)
# ggsave("out/nuts.pdf", plot = nuts, width = 5, height = 4)

#### reformating nutrient data ####
CN1<-Complete_Nutrient_1
CN1[c(4:5)]<-scale(CN1[c(4:5)],center=TRUE,scale=TRUE)
CN1_1<-CN1[c(1,4,5)]

nut_cor<-ggpairs(CN1_1,mapping = aes(colour = Habitat),columns = 2:3,
  upper = list(continuous = habitat_cor_panel),
  diag = list(continuous = GGally::wrap("densityDiag", alpha = 0.7)),
  lower = list(continuous = GGally::wrap("points", alpha = 0.7))) +
  scale_colour_manual(aesthetics = c("colour", "fill"),
    limits = names(habitat_colours),values = habitat_colours) +
  theme_minimal() +
  theme(strip.text = element_text(size = 11, face = "bold"),
        panel.spacing = grid::unit(1.2, "lines"))

# ggsave("out/nut_cor.pdf", plot = nut_cor, width = 5, height = 4)

NutrientNH3<-LongNutrient_1 %>% filter(Chemical=="Nitrate")
NutrientAmmonium<-LongNutrient_1 %>% filter(Chemical=="Ammonium")
#summary(NutrientNH3)
#summary(NutrientAmmonium)

NutrientM<-LongNutrient_1 %>% filter(Habitat=="Meadow")
#summary(NutrientM)
NutrientU<-LongNutrient_1 %>% filter(Habitat=="Understory")
#summary(NutrientU)

#### Nutrient mixed models ####
#chem diff
chem_dif<-lmer(Conc~Chemical+(1|Site),data=LongNutrient_1)
anova(chem_dif)


#pH and Habitat
pHNut<-lmer(pH~Habitat+(1|Site),data=LongNutrient_1)
anova(pHNut)

#Moisture and Habitat
MoiNut<-lmer(Moisture~Habitat+(1|Site),data=LongNutrient_1)
anova(MoiNut)

#Ammonium and Habitat
AmmNut<-lmer(Conc~Habitat+(1|Site),data=NutrientAmmonium)
anova(AmmNut)

#Nitrate and Habitat
NitNut<-lmer(Conc~Habitat+(1|Site),data=NutrientNH3)
anova(NitNut)

#Concentration and Habitat
ConNut<-lmer(Conc~Habitat+Chemical+(1|Site),data=LongNutrient_1)
anova(ConNut)

#Concentration, Habitat and Chemical
ConInt<-lmer(Conc~Habitat*Chemical+(1|Site),data=LongNutrient_1)
anova(ConInt)


Flmer2<-lmer(Conc~Habitat+Chemical+pH+Moisture+(1|Site), data=LongNutrient_1)
summary(Flmer2)$coef
summary(Flmer2)
anova(Flmer2)

Mod2<-lmer(Conc~Habitat*Chemical*pH*Moisture+(1|Site),data=LongNutrient_1)
summary(Mod2)$coef
anova(Mod2)

E3<-emmeans::emmeans(Mod2,~Habitat|Chemical,adjust="tukey")
E3 %>% pairs()
E4<-emmeans::emmeans(Mod2,~Chemical|Habitat,adjust="tukey")
E4 %>% pairs()


