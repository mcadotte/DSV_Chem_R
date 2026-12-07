##Community effects of chemicals
source("01_data_import.R")
source("02_Chem_analysis.R")
source("03_ordination.R")

#### Effects on richness ####
Rich<-apply(com_mat,1,function(x) sum(x > 0))

com_dat<-data.frame(Plot = names(Rich),Rich,VIRO,row.names = NULL)

com_dat_chem<-com_dat[match(AvgChem$ID,com_dat$Plot),]
com_dat_chem<-cbind(com_dat_chem,AvgChem[,4:7])



#site
com_dat_chem$Site <- sub("_.*", "", com_dat_chem$Plot)

Hab<-substr(com_dat_chem$Site,1,1)
com_dat_chem$Habitat<-"Meadow"
com_dat_chem$Habitat[Hab=="U"]<-"Understory"

m_V <- glmer(Rich ~ VIRO + (1|Site), family = poisson, data = com_dat_chem) 
summary(m_V)
anova(m_V)
AIC(m_V)

#plot this
DSV_R<-ggplot(aes(x=VIRO,y=Rich),data=com_dat_chem) +
  geom_point(alpha=0.6,colour = "#bd7217") +
  geom_smooth(method=lm,colour = "#bd7217") +
  theme_bw(base_size = 19)+
  theme(legend.position = "none")+
  xlab(expression(paste(italic("V.rossicum")," ","Percent cover"))) +
  ylab("Plant species richness")

# ggsave("out/DSV_R.pdf", plot = DSV_R, width = 6.5, height = 4.5)

m_S <- glmer(Rich ~ Seco_PIA + (1|Site), family = poisson, data = com_dat_chem) 
summary(m_S)
AIC(m_S)

m_A <- glmer(Rich ~ Antofine + (1|Site), family = poisson, data = com_dat_chem) 
summary(m_A)
AIC(m_A)

m_D <- glmer(Rich ~ Dehydroantofine + (1|Site), family = poisson, data = com_dat_chem) 
summary(m_D)
AIC(m_D)

m_T <- glmer(Rich ~ Hydroxylated_PIA + (1|Site), family = poisson, data = com_dat_chem) 
summary(m_T)
AIC(m_T)

#remove effect of DSV abundance
com_dat_chem$Residuals<-residuals(m_V)

m_Sr <- lm(Residuals ~ Seco_PIA , data = com_dat_chem) 
summary(m_Sr)
AIC(m_Sr)

m_Ar <- lm(Residuals ~ Antofine , data = com_dat_chem) 
summary(m_Ar)
AIC(m_Ar)

m_Dr <- lm(Residuals ~ Dehydroantofine , data = com_dat_chem) 
summary(m_Dr)
AIC(m_Dr)

m_Tr <- lm(Residuals ~ Hydroxylated_PIA , data = com_dat_chem) 
summary(m_Tr)
AIC(m_Tr)



#### SEM ####
#with habitat
sem_mod_h <- psem(
  
  lmer(VIRO ~ Habitat + (1 | Site), data = com_dat_chem),
  
  lmer(Seco_PIA ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Antofine ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Dehydroantofine ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Hydroxylated_PIA ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Rich ~ Habitat + VIRO + Seco_PIA + Antofine + Dehydroantofine + Hydroxylated_PIA +
         (1 | Site), data = com_dat_chem),
  
  # correlated chemical responses
  Seco_PIA %~~% Antofine,
  Seco_PIA %~~% Dehydroantofine,
  Seco_PIA %~~% Hydroxylated_PIA,
  Antofine %~~% Dehydroantofine,
  Antofine %~~% Hydroxylated_PIA,
  Dehydroantofine %~~% Hydroxylated_PIA
)

summary(sem_mod_h)

set.seed(123)

boot_sem_h <- bootEff(sem_mod_h,R = 1000,ran.eff = "Site")

sem_eff_h <- semEff(boot_sem_h,predictors = NULL)

summary(sem_eff_h)

#getDirEffTable(sem_eff_h, responses = "Rich")
#getIndEffTable(sem_eff_h, responses = "Rich")
#getTotEffTable(sem_eff_h, responses = "Rich")
#getMedEffTable(sem_eff_h, responses = "Rich")

#quartz()
#plot(sem_mod_h,ns_dashed=TRUE,show = "unstd")


eff_plot_h <- getEffTable(sem_eff_h, responses = "Rich")

eff_plot_h

SEM_for_h<- ggplot(aes(x = effect, y = reorder(predictor, effect),
                     xmin = lower_ci, xmax = upper_ci), data=eff_plot_h) +
  geom_vline(xintercept = 0,linetype = "dashed") +
  geom_errorbarh(height = 0.15) +
  geom_point(size = 3) +
  facet_wrap(~ effect_type, scales = "free_y") +
  scale_y_discrete(
    labels = function(x) { x[x == "VIRO"] <- "italic(V.~ross.)"
    parse(text = x)}) +
  labs( x = "Standardized effect",y = NULL) +
  theme_minimal(base_size = 15)+
  theme(axis.text.x = element_text(size = 10))
# ggsave("out/SEM_for_h.pdf", plot = SEM_for_h, width = 5.5, height = 4)



#without habitat
sem_mod2 <- psem(
  
  lmer(Seco_PIA ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Antofine ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Dehydroantofine ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Hydroxylated_PIA ~ VIRO + (1 | Site), data = com_dat_chem),
  
  lmer(Rich ~ VIRO + Seco_PIA + Antofine + Dehydroantofine + Hydroxylated_PIA +
     (1 | Site), data = com_dat_chem),
  
  # correlated chemical responses
  Seco_PIA %~~% Antofine,
  Seco_PIA %~~% Dehydroantofine,
  Seco_PIA %~~% Hydroxylated_PIA,
  Antofine %~~% Dehydroantofine,
  Antofine %~~% Hydroxylated_PIA,
  Dehydroantofine %~~% Hydroxylated_PIA
)

summary(sem_mod2)

set.seed(123)

boot_sem2 <- bootEff(sem_mod2,R = 1000,ran.eff = "Site")

sem_eff2 <- semEff(boot_sem2,predictors = "VIRO")

summary(sem_eff2)

getDirEffTable(sem_eff2, responses = "Rich")
getIndEffTable(sem_eff2, responses = "Rich")
getTotEffTable(sem_eff2, responses = "Rich")
getMedEffTable(sem_eff2, responses = "Rich")

quartz()
plot(sem_mod2,ns_dashed=TRUE)


eff_plot2 <- getEffTable(sem_eff, responses = "Rich")

eff_plot2

SEM_for2<- ggplot(aes(x = effect, y = reorder(predictor, effect),
  xmin = lower_ci, xmax = upper_ci), data=eff_plot2) +
  geom_vline(xintercept = 0,linetype = "dashed") +
  geom_errorbarh(height = 0.15) +
  geom_point(size = 3) +
  facet_wrap(~ effect_type, scales = "free_y") +
  scale_y_discrete(
    labels = function(x) { x[x == "VIRO"] <- "italic(V.~ross.)"
      parse(text = x)}) +
  labs( x = "Standardized effect",y = NULL) +
  theme_minimal(base_size = 15)+
  theme(axis.text.x = element_text(size = 10))
# ggsave("out/SEM_for2.pdf", plot = SEM_for2, width = 5.5, height = 4)

