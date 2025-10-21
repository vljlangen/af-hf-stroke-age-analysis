# Load required libraries
library(cohorttools)
library(haven)
library(ggplot2)
library(RColorBrewer)
library(Epi)
library(splines)
library(scales)

# Define color palette for plots
pastel_colors <- c("#AEC6CF", "#FFB347", "#B39EB5", "#77DD77", "#FF6961")

# Load the incident cohort dataset
Ranalyysit.dt <- data.frame(read_sav("incidentCohort.sav"))
head(Ranalyysit.dt)




# Check date ranges in the dataset
with(Ranalyysit.dt,range(cal.yr(DateISorLoppuOrDeath,format = "%Y-%m-%d") ))
with(Ranalyysit.dt,range(cal.yr(kuolpvmSPSSdate,format = "%Y-%m-%d"),na.rm = TRUE))

# Create entry and exit status variables for Lexis object
# SOF = Start of Follow-up, EOF = End of Follow-up, IS = Ischemic Stroke
apu1<-with(Ranalyysit.dt,factor(rep("SOF",nrow(Ranalyysit.dt)),levels=c("SOF","EOF","IS")))
apu2<-with(Ranalyysit.dt,factor(ifelse(ISaftercohortall==1,"IS","EOF"),levels=c("SOF","EOF","IS")))

table(apu1,useNA = "always")
table(apu2,useNA = "always")

# Create Lexis object for survival analysis
# Entry: age at cohort entry, follow-up start, calendar period
# Duration: time from cohort entry to stroke/death/end of follow-up
tmp.dt<-Lexis(entry=list(age=Age,
                         fu=0,
                         per=cal.yr(CohortEntryDate,format = "%Y-%m-%d")),
              duration = cal.yr(DateISorLoppuOrDeath,format = "%Y-%m-%d")-
                cal.yr(CohortEntryDate,format = "%Y-%m-%d"),
              entry.status = apu1,
              exit.status = apu2,
              id=SID,
              data=Ranalyysit.dt)
# NOTE: Dropping  249  rows with duration of follow up < tol

summary(tmp.dt)
timeScales(tmp.dt)

# Split Lexis object at anticoagulation start date
# AK = Anticoagulation
tmp.dt1<-cutLexis(data = tmp.dt,
                  cut=cal.yr(tmp.dt$ostodate,format = "%Y-%m-%d"),
                  timescale = "per",
                  new.state = "AK",
                  new.scale = "AK.Start"
)
summary(tmp.dt1)


# Split Lexis object at anticoagulation end date (120 days after last prescription)
tmp.dt2<-cutLexis(data = tmp.dt1,
                  cut=cal.yr(tmp.dt1$LastAKdateplus120days,format = "%Y-%m-%d"),
                  timescale = "per",
                  new.state = "AK.quitted",
                  new.scale = "AK.quit"
)

summary(tmp.dt2)



# Visualize the Lexis object structure
boxesLx(tmp.dt2,show.persons=FALSE)




# Split by calendar year (per)
range(tmp.dt2$per)
# Split by calendar year periods for time-varying analysis
tmp.dt3_withOAC<-splitLexis(lex=tmp.dt2,time.scale = "per",breaks = c(2009,2011,2013,2015,2017))


# Year as factor
tmp.dt3_withOAC$per.c<-timeBand(lex = tmp.dt3_withOAC,time.scale = "per",type="factor")
# Year numeric
tmp.dt3_withOAC$per.num<-with(tmp.dt3_withOAC,per+lex.dur/2)

# Calculate age at middle of each time slice for more accurate age representation
tmp.dt3_withOAC$age <- (tmp.dt3_withOAC$age + (tmp.dt3_withOAC$lex.dur / 2))



# Age as factor, age in middle of time slice
# Create age categories for categorical analysis
apu<-with(tmp.dt3_withOAC,cut(age+lex.dur/2,c(0,50,60,70,80,90,Inf)))
tmp.dt3_withOAC$age.c<-apu
table(apu,tmp.dt3_withOAC$lex.Xst)


# Variable names

names(tmp.dt3_withOAC)

# Sex
# Convert sex variable to factor with proper labels
apu<-factor(unclass(tmp.dt3_withOAC$SukupuoliBin),levels=0:1,labels =c("female","male"))
tmp.dt3_withOAC$sex<-apu
# Other variables
apu<-unclass(tmp.dt3_withOAC$HyperlipidemiaBOAC);table(apu)
tmp.dt3_withOAC$Hyperlipidemia<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$HypertensionBOAC);table(apu)
tmp.dt3_withOAC$Hypertension<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$DiabetesBOAC);table(apu)
tmp.dt3_withOAC$Diabetes<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$CongestiveHeartFailureBOAC);table(apu)
tmp.dt3_withOAC$HF<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$AbnormalLiverFunctionBOAC);table(apu)
tmp.dt3_withOAC$LiverVT<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$AbnormalRenalFunctionBOAC);table(apu)
tmp.dt3_withOAC$RenalVT<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$BleedingsBOAC);table(apu)
tmp.dt3_withOAC$Bleeding<-factor(apu,levels=0:1,labels =c("no","yes"))



apu<-unclass(tmp.dt3_withOAC$AlcoholBOAC);table(apu)
tmp.dt3_withOAC$ALKO<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$AnyVascularDiseaseBOAC);table(apu)
tmp.dt3_withOAC$anyvasc<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$CancerBeforeOrAtCohort);table(apu)
tmp.dt3_withOAC$cancer<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$DementiaBOAC);table(apu)
tmp.dt3_withOAC$dementia<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$PsychiatricDiseaseBOAC);table(apu)
tmp.dt3_withOAC$psychiatric<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$Incometertiles);table(apu)
tmp.dt3_withOAC$income_tiles<-factor(apu,levels=1:3,labels =c("low","mid", "high"))

apu<-unclass(tmp.dt3_withOAC$IschemicStrokeBOAC);table(apu)
tmp.dt3_withOAC$stroke<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3_withOAC$DM1onlyins2insoral3oral4noMed);table(apu)
tmp.dt3_withOAC$DM1onlyins2insoral3oral4noMed<-factor(apu,levels=0:4)
# etc.

#------------------------------
# Rate table
#------------------------------

# Create rate table with incidence rates and rate ratios
# lex.Xst=="IS" indicates ischemic stroke events
tmp.rt<-mkratetable(Surv(lex.dur,lex.Xst=="IS")~per.c+age.c+Relevel(lex.Cst,list(1,2,3,4))+
                      sex+Hyperlipidemia+Hypertension+Diabetes+psychiatric+dementia+cancer+anyvasc+DM1onlyins2insoral3oral4noMed+ALKO+Bleeding+stroke+LiverVT+RenalVT+HF,
                    data=tmp.dt3_withOAC,scale=100,add.RR = TRUE)

sink(file="RateTableISallaftercohort.html")
knitr::kable(tmp.rt,caption="Rate table (1/100 person years)",format="html",digits=3)
sink()

#------------------------------
# Poisson models
#------------------------------

# Fit Poisson regression model for stroke incidence
# Model 1: Base model with all covariates
tmp.m1 <- glm(cbind(lex.Xst=="IS",lex.dur) ~ Relevel(lex.Cst,list(1,2,3,4))+sex+age.c+Hypertension+
                Hyperlipidemia+psychiatric+dementia+cancer+
                anyvasc+ALKO+Bleeding+stroke+LiverVT+RenalVT+HF+Diabetes+per.c,
              data=tmp.dt3_withOAC,family="poisreg")


round(ci.exp(tmp.m1),3)

tmp.m2 <- update(tmp.m1, ~ .+Diabetes:per.c)

round(ci.exp(tmp.m2),3)


sink(file="IRRTulosISallaftercohort.html")

knitr::kable(round(ci.exp(tmp.m1),3),caption="IRR from Poisson regression model",format="html")
knitr::kable(round(ci.exp(tmp.m2),3),caption="IRR from Poisson regression model",format="html")

sink()


###### New code from Jari, age as continuous######
library(showtext)


#------------------------------
# Age as continuous
# 21-10-2024
#------------------------------

boxesLx(tmp.dt3_withOAC,prop.penwidth = TRUE,scale.Y = 1000,show.loop = FALSE,show.persons = TRUE)

summary(tmp.dt3_withOAC$age)
trunc(quantile(tmp.dt3_withOAC$age,c(0:5)/5))
trunc(quantile(tmp.dt3_withOAC$age,c(0:3)/3))
trunc(quantile(tmp.dt$age,c(0:3)/3))
trunc(quantile(tmp.dt$age,c(0:4)/4))
trunc(quantile(tmp.dt3_withOAC$age,c(0:4)/4))
trunc(quantile(tmp.dt3_withOAC$age,c(0:10)/10))

# Define spline knots for age (continuous modeling)
kn.age<-c(65 , 80 , 83)
#kn.age<-c(63  , 71  , 78 ,  84 )
#kn.age<-c(65  , 75  , 83)
# Drop unused levels
tmp.dt3_withOAC$lex.Cst<-droplevels(tmp.dt3_withOAC$lex.Cst)

tmp.m1.agejatkDM <- glm(cbind(lex.Xst=="IS",lex.dur) ~ lex.Cst+sex+ns(age,knots = kn.age)+Hypertension+
                          Hyperlipidemia+psychiatric+dementia+cancer+
                          anyvasc+ALKO+Bleeding+stroke+LiverVT+RenalVT+HF+Diabetes+per.c,
                        data=tmp.dt3_withOAC,family="poisreg")

tmp.m1.agejatk.1DM <-update(tmp.m1.agejatkDM,~.+Diabetes:ns(age,knots = kn.age))
anova(tmp.m1.agejatkDM,tmp.m1.agejatk.1DM, test="Chisq")

###### Heart failure####

# Drop unused levels
tmp.dt3_withOAC$lex.Cst <- droplevels(tmp.dt3_withOAC$lex.Cst)

# Base model without interaction
tmp.m1.agejatkHF <- glm(cbind(lex.Xst == "IS", lex.dur) ~ lex.Cst + sex + ns(age, knots = kn.age) +
                          Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                          ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                        data = tmp.dt3_withOAC, family = "poisreg")

# Model with age × anyvasc interaction
tmp.m1.agejatk.1HF <- update(tmp.m1.agejatkDM, ~ . + HF:ns(age, knots = kn.age))

# Compare models
anova(tmp.m1.agejatkHF, tmp.m1.agejatk.1HF, test = "Chisq")

# Data for prediction
tmp.dfHF <- with(tmp.dt3_withOAC,
                 expand.grid(lex.Cst = sort(unique(lex.Cst)),
                             sex = sort(unique(sex))[1],
                             per.c = sort(unique(per.c))[1],
                             Hypertension = sort(unique(Hypertension))[1],
                             Diabetes = sort(unique(Diabetes))[1],
                             Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                             psychiatric = sort(unique(psychiatric))[1],
                             dementia = sort(unique(dementia))[1],
                             cancer = sort(unique(cancer))[1],
                             ALKO = sort(unique(ALKO))[1],
                             Bleeding = sort(unique(Bleeding))[1],
                             stroke = sort(unique(stroke))[1],
                             LiverVT = sort(unique(LiverVT))[1],
                             RenalVT = sort(unique(RenalVT))[1],
                             anyvasc = sort(unique(anyvasc))[1],
                             age = seq(from = 20, to = 107, length = 87),
                             HF = sort(unique(HF))))

# Model matrix including age × anyvasc interaction
tmp.mtrHF <- model.matrix(~ lex.Cst + sex + ns(age, knots = kn.age) + Hypertension + Diabetes + 
                            Hyperlipidemia + psychiatric + dementia + cancer + ALKO + Bleeding +
                            stroke + LiverVT + RenalVT + HF + anyvasc + per.c + 
                            ns(age, knots = kn.age):HF,
                          data = tmp.dfHF)

# Contrast for anyvasc == "yes"
apu.allHF <- data.frame(ci.exp(tmp.m1.agejatk.1HF,
                               ctr.mat = tmp.mtrHF[tmp.dfHF$HF == "yes", ] -
                                 tmp.mtrHF[tmp.dfHF$HF != "yes", ]))
colnames(apu.allHF)[1:3] <- c("MRR", "MRR.lo", "MRR.hi")
apu.allHF$age <- tmp.dfHF$age[tmp.dfHF$HF == "yes"]

# Plot

contplotHF <- ggplot(apu.allHF, aes(x = age, y = MRR)) +
  geom_ribbon(aes(ymin = MRR.lo, ymax = MRR.hi),
              fill = pastel_colors[2], alpha = 0.3) +
  geom_line(color = pastel_colors[1], size = 1.2) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", size = 0.6) +
  scale_y_continuous(breaks = seq(0, 5, by = 1)) +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100)) +
  labs(
    x = "Age (years)",
    y = "Adjusted incidence rate ratio",
    title = "Heart failure vs. no heart failure"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )

# Load necessary libraries


# Define age spline knots
#kn.age <- c(65, 74, 82)

# Drop unused levels for event status
tmp.dt3_withOAC$lex.Cst <- droplevels(tmp.dt3_withOAC$lex.Cst)

# Make sure stroke is a factor
tmp.dt3_withOAC$stroke <- factor(tmp.dt3_withOAC$stroke)

# Fit base model with age as a spline (no interaction)
tmp.m1.ageOnly <- glm(cbind(lex.Xst == "IS", lex.dur) ~ 
                        lex.Cst + sex + ns(age, knots = kn.age) +
                        Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                        ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                      data = tmp.dt3_withOAC, family = "poisreg")

# Create prediction dataset (fix covariates to baseline/first level)
tmp.dfAge <- with(tmp.dt3_withOAC,
                  expand.grid(lex.Cst = sort(unique(lex.Cst))[2],
                              sex = sort(unique(sex))[1],
                              per.c = sort(unique(per.c))[1],
                              Hypertension = sort(unique(Hypertension))[1],
                              Diabetes = sort(unique(Diabetes))[1],
                              Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                              psychiatric = sort(unique(psychiatric))[1],
                              dementia = sort(unique(dementia))[1],
                              cancer = sort(unique(cancer))[1],
                              ALKO = sort(unique(ALKO))[1],
                              Bleeding = sort(unique(Bleeding))[1],
                              stroke = sort(unique(stroke))[1],
                              LiverVT = sort(unique(LiverVT))[1],
                              RenalVT = sort(unique(RenalVT))[1],
                              HF = sort(unique(HF))[1],
                              anyvasc = sort(unique(anyvasc))[1],
                              age = seq(from = 20, to = 107, length = 87)))

# Build model matrix
tmp.mtrAge <- model.matrix(~ lex.Cst + sex + ns(age, knots = kn.age) +
                             Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                             ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                           data = tmp.dfAge)

# Define reference age and build contrast matrix
age.ref <- 65
ref.row <- which.min(abs(tmp.dfAge$age - age.ref))
ctr.mat <- sweep(tmp.mtrAge, 2, tmp.mtrAge[ref.row, ])

# Get IRR (vs age 65) with CIs
apu.allAge <- data.frame(ci.exp(tmp.m1.ageOnly, ctr.mat = ctr.mat))
colnames(apu.allAge)[1:3] <- c("IRR", "IRR.lo", "IRR.hi")
apu.allAge$age <- tmp.dfAge$age

# Plot the result
library(RColorBrewer)
set1_colors <- brewer.pal(n = 3, name = "Set1")  # Red, Blue, Green

contplotIRRage <- ggplot(apu.allAge, aes(x = age, y = IRR)) +
  geom_ribbon(aes(ymin = IRR.lo, ymax = IRR.hi), fill = set1_colors[2], alpha = 0.3) +  # Blue ribbon
  geom_line(color = set1_colors[1], size = 1.2) +  # Red line
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", size = 0.6) +
  geom_vline(xintercept = 65, linetype = "dotted", color = "red", size = 0.8) +
  labs(
    y = "IRR (vs age 65)",
    x = "Age (years)",
    title = "Age-specific IRR for Stroke (IS Outcome), Ref: Age 65"
  ) +
  scale_y_continuous(breaks = seq(0, 5, 1)) +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100)) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )


# Print plot
print(contplotIRRage)



# 1. Define spline knots
#kn.age <- c(65, 74, 82)

# 2. Fit unadjusted Poisson model with only age
model_unadj_age <- glm(cbind(lex.Xst == "IS", lex.dur) ~ ns(age, knots = kn.age),
                       data = tmp.dt3_withOAC, family = "poisreg")

# 3. Create prediction dataset with only age
tmp.dfAge <- data.frame(age = seq(from = 20, to = 107, length.out = 87))

# 4. Build model matrix with only age spline
tmp.mtrAge <- model.matrix(~ ns(age, knots = kn.age), data = tmp.dfAge)

# 5. Define reference row (age 65)
age.ref <- 65
ref.row <- which.min(abs(tmp.dfAge$age - age.ref))

# 6. Contrast matrix (subtract reference row)
ctr.mat <- sweep(tmp.mtrAge, 2, tmp.mtrAge[ref.row, ])

# 7. Get IRRs (vs age 65) and CIs
apu.allAge <- data.frame(ci.exp(model_unadj_age, ctr.mat = ctr.mat))
colnames(apu.allAge)[1:3] <- c("IRR", "IRR.lo", "IRR.hi")
apu.allAge$age <- tmp.dfAge$age

# 8. Plot
contplotIRRage_unadj <-  ggplot(apu.allAge, aes(x = age, y = IRR)) +
  geom_ribbon(aes(ymin = IRR.lo, ymax = IRR.hi), fill = set1_colors[2], alpha = 0.3) +  # Blue ribbon
  geom_line(color = set1_colors[1], size = 1.2) +  # Red line
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", size = 0.6) +
  geom_vline(xintercept = 65, linetype = "dotted", color = "red", size = 0.8) +
  labs(
    y = "Incidence rate ratio (vs. age 65)",
    x = "Age (years)",
    title = "Incidence rate ratio (age of 65 years as reference)"
  ) +
  scale_y_continuous(breaks = seq(0, 5, 1)) +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100)) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )
# 9. Print
print(contplotIRRage_unadj)



####ABSOLUTE RATE DIFFERENCES#####



# 1. Define spline knots for age
#kn.age <- c(65, 74, 82)

# 2. Fit the same base model (age as spline, no interactions)
tmp.m1.ageOnly <- glm(cbind(lex.Xst == "IS", lex.dur) ~ 
                        lex.Cst + sex + ns(age, knots = kn.age) +
                        Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                        ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                      data = tmp.dt3_withOAC, family = "poisreg")

# 3. Create new dataset with age varying and other covariates fixed
tmp.dfAge <- with(tmp.dt3_withOAC,
                  expand.grid(lex.Cst = sort(unique(lex.Cst))[1],
                              sex = sort(unique(sex))[1],
                              per.c = sort(unique(per.c))[1],
                              Hypertension = sort(unique(Hypertension))[1],
                              Diabetes = sort(unique(Diabetes))[1],
                              Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                              psychiatric = sort(unique(psychiatric))[1],
                              dementia = sort(unique(dementia))[1],
                              cancer = sort(unique(cancer))[1],
                              ALKO = sort(unique(ALKO))[1],
                              Bleeding = sort(unique(Bleeding))[1],
                              stroke = sort(unique(stroke))[1],
                              LiverVT = sort(unique(LiverVT))[1],
                              RenalVT = sort(unique(RenalVT))[1],
                              HF = sort(unique(HF))[1],
                              anyvasc = sort(unique(anyvasc))[1],
                              age = seq(from = 20, to = 107, length = 87)))

# 4. Predict from model on new data
pred_age <- predict(tmp.m1.ageOnly, newdata = tmp.dfAge, type = "link", se.fit = TRUE)

# 5. Convert from log(rate) to rate per 100 person-years
rate <- 100 * exp(pred_age$fit)
rate_lo <- 100 * exp(pred_age$fit - 1.96 * pred_age$se.fit)
rate_hi <- 100 * exp(pred_age$fit + 1.96 * pred_age$se.fit)

# 6. Combine to data frame
rate.df <- data.frame(
  age = tmp.dfAge$age,
  rate = rate,
  rate_lo = rate_lo,
  rate_hi = rate_hi
)

# 7. Plot
plot_abs_rate <- ggplot(rate.df, aes(x = age, y = rate)) +
  geom_ribbon(aes(ymin = rate_lo, ymax = rate_hi), fill = "orange", alpha = 0.3) +
  geom_line(color = "darkorange", size = 1) +
  labs(y = "Adjusted Rate (per 100 PY)", x = "Age (years)",
       title = "Adjusted Absolute Incidence Rate by Age") +
  theme_minimal() +
  coord_cartesian(xlim = c(40, 100))

print(plot_abs_rate)


# 1. Define spline knots
#kn.age <- c(65, 74, 82)

# 2. Fit unadjusted Poisson model with only age (as spline)
model_unadj <- glm(cbind(lex.Xst == "IS", lex.dur) ~ ns(age, knots = kn.age),
                   data = tmp.dt3_withOAC, family = "poisreg")

# 3. Create prediction data frame for a range of ages
pred_df <- data.frame(age = seq(from = 20, to = 107, length.out = 200))

# 4. Predict from model
pred <- predict(model_unadj, newdata = pred_df, type = "link", se.fit = TRUE)

# 5. Transform to incidence rates per 100 PY
pred_df$rate <- 100 * exp(pred$fit)
pred_df$lo <- 100 * exp(pred$fit - 1.96 * pred$se.fit)
pred_df$hi <- 100 * exp(pred$fit + 1.96 * pred$se.fit)

# 6. Plot
plot_unadj_rate <- ggplot(pred_df, aes(x = age, y = rate)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = pastel_colors[2], alpha = 0.3) +
  geom_line(color = pastel_colors[1], size = 1.2) +
  
  coord_cartesian(xlim = c(40, 100),ylim = c(0, 6)) +
  labs(
    title = "Entire follow-up",
    x = "Age (years)",
    y = "Crude rate per 100 patient-years"
  ) +
  theme_minimal(base_family = "sans") +  # fallback font
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 14),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    plot.caption = element_text(size = 10, color = "gray40", hjust = 1),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )

plot_unadj_rate



# 1. Prediction grid: vary HF
tmp.dfHF <- with(tmp.dt3_withOAC,
                 expand.grid(lex.Cst = sort(unique(lex.Cst))[1],
                             sex = sort(unique(sex))[1],
                             per.c = sort(unique(per.c))[1],
                             Hypertension = sort(unique(Hypertension))[1],
                             Diabetes = sort(unique(Diabetes))[1],
                             Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                             psychiatric = sort(unique(psychiatric))[1],
                             dementia = sort(unique(dementia))[1],
                             cancer = sort(unique(cancer))[1],
                             ALKO = sort(unique(ALKO))[1],
                             Bleeding = sort(unique(Bleeding))[1],
                             stroke = sort(unique(stroke))[1],
                             LiverVT = sort(unique(LiverVT))[1],
                             RenalVT = sort(unique(RenalVT))[1],
                             HF = sort(unique(HF)),
                             anyvasc = sort(unique(anyvasc))[1],
                             age = seq(from = 20, to = 107, length = 87)))

# 2. Predict from model (assumes HF × age interaction is included)
pred_all <- predict(tmp.m1.agejatk.1HF, newdata = tmp.dfHF, type = "link", se.fit = TRUE)

# 3. Subset predictions: HF yes vs no
pred_yes <- pred_all
pred_no <- pred_all

pred_yes$fit    <- pred_all$fit[tmp.dfHF$HF == "yes"]
pred_yes$se.fit <- pred_all$se.fit[tmp.dfHF$HF == "yes"]

pred_no$fit     <- pred_all$fit[tmp.dfHF$HF == "no"]
pred_no$se.fit  <- pred_all$se.fit[tmp.dfHF$HF == "no"]

# 4. ARD calculation (per 100 PY)
rate_yes <- exp(pred_yes$fit)
rate_no  <- exp(pred_no$fit)

rate_diff <- 100 * (rate_yes - rate_no)
rate_diff_se <- 100 * sqrt((rate_yes * pred_yes$se.fit)^2 + (rate_no * pred_no$se.fit)^2)

# 5. Combine into data frame
ard.df <- data.frame(
  age = tmp.dfHF$age[tmp.dfHF$HF == "yes"],
  rate_diff = rate_diff,
  lo = rate_diff - 1.96 * rate_diff_se,
  hi = rate_diff + 1.96 * rate_diff_se
)

# 6. Plot
plot_ard_HF <- ggplot(ard.df, aes(x = age, y = rate_diff)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = set1_colors[2], alpha = 0.3) +
  geom_line(color = set1_colors[1], size = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", size = 0.6) +
  coord_cartesian(xlim = c(40, 100), ylim = c(-2, 4),) +
  scale_y_continuous(breaks = seq(-2, 4, by = 1)) +
  labs(
    x = "Age (years)",
    y = "Rate difference (events per 100 patient-years)",
    title = "Heart failure vs. no heart failure"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )

print(plot_ard_HF)




###WITHOUT OAC####




Ranalyysit.dt <- data.frame(read_sav("incidentCohort.sav"))
head(Ranalyysit.dt)




with(Ranalyysit.dt,range(cal.yr(EndDATEostoORisORdeathORend,format = "%Y-%m-%d") ))
with(Ranalyysit.dt,range(cal.yr(kuolpvmSPSSdate,format = "%Y-%m-%d"),na.rm = TRUE))

apu1<-with(Ranalyysit.dt,factor(rep("SOF",nrow(Ranalyysit.dt)),levels=c("SOF","EOF","IS")))
apu2<-with(Ranalyysit.dt,factor(ifelse(ISallBeforeOAC==1,"IS","EOF"),levels=c("SOF","EOF","IS")))

table(apu1,useNA = "always")
table(apu2,useNA = "always")

tmp.dt2<-Lexis(entry=list(age=Age,
                          fu=0,
                          per=cal.yr(CohortEntryDate,format = "%Y-%m-%d")),
               duration = cal.yr(EndDATEostoORisORdeathORend,format = "%Y-%m-%d")-
                 cal.yr(CohortEntryDate,format = "%Y-%m-%d"),
               entry.status = apu1,
               exit.status = apu2,
               id=SID,
               data=Ranalyysit.dt)
# NOTE: Dropping  249  rows with duration of follow up < tol

summary(tmp.dt2)
timeScales(tmp.dt2)



# Visualize the Lexis object structure
boxesLx(tmp.dt2,show.persons=FALSE)




# Split by calendar year (per)
range(tmp.dt2$per)
tmp.dt3<-splitLexis(lex=tmp.dt2,time.scale = "per",breaks = c(2009,2011,2013,2015,2017))


# Year as factor
tmp.dt3$per.c<-timeBand(lex = tmp.dt3,time.scale = "per",type="factor")
# Year numeric
tmp.dt3$per.num<-with(tmp.dt3,per+lex.dur/2)

tmp.dt3$age <- (tmp.dt3$age + (tmp.dt3$lex.dur / 2))


# Age as factor, age in middle of time slice
apu<-with(tmp.dt3,cut(age+lex.dur/2,c(0,50,60,70,80,90,Inf)))
tmp.dt3$age.c<-apu
table(apu,tmp.dt3$lex.Xst)

# Variable names
names(tmp.dt3)

# Sex
apu<-factor(unclass(tmp.dt3$SukupuoliBin),levels=0:1,labels =c("female","male"))
tmp.dt3$sex<-apu
# Other variables
apu<-unclass(tmp.dt3$HyperlipidemiaBOAC);table(apu)
tmp.dt3$Hyperlipidemia<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$HypertensionBOAC);table(apu)
tmp.dt3$Hypertension<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$DiabetesBOAC);table(apu)
tmp.dt3$Diabetes<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$CongestiveHeartFailureBOAC);table(apu)
tmp.dt3$HF<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$AbnormalLiverFunctionBOAC);table(apu)
tmp.dt3$LiverVT<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$AbnormalRenalFunctionBOAC);table(apu)
tmp.dt3$RenalVT<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$BleedingsBOAC);table(apu)
tmp.dt3$Bleeding<-factor(apu,levels=0:1,labels =c("no","yes"))



apu<-unclass(tmp.dt3$AlcoholBOAC);table(apu)
tmp.dt3$ALKO<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$AnyVascularDiseaseBOAC);table(apu)
tmp.dt3$anyvasc<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$CancerBeforeOrAtCohort);table(apu)
tmp.dt3$cancer<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$DementiaBOAC);table(apu)
tmp.dt3$dementia<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$PsychiatricDiseaseBOAC);table(apu)
tmp.dt3$psychiatric<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$Incometertiles);table(apu)
tmp.dt3$income_tiles<-factor(apu,levels=1:3,labels =c("low","mid", "high"))

apu<-unclass(tmp.dt3$IschemicStrokeBOAC);table(apu)
tmp.dt3$stroke<-factor(apu,levels=0:1,labels =c("no","yes"))

apu<-unclass(tmp.dt3$DM1onlyins2insoral3oral4noMed);table(apu)
tmp.dt3$DM1onlyins2insoral3oral4noMed<-factor(apu,levels=0:4)
# etc.



#------------------------------
# Rate table
#------------------------------

tmp.rt<-mkratetable(Surv(lex.dur,lex.Xst=="IS")~per.c+age.c+
                      sex+Hyperlipidemia+Hypertension+Diabetes+psychiatric+dementia+cancer+anyvasc+DM1onlyins2insoral3oral4noMed+ALKO+Bleeding+stroke+LiverVT+RenalVT+HF,
                    data=tmp.dt3,scale=100,add.RR = TRUE)

sink(file="RateTableISallaftercohortNOOAC.html")
knitr::kable(tmp.rt,caption="Rate table (1/100 person years)",format="html",digits=3)
sink()

#------------------------------
# Poisson models
#------------------------------

tmp.m1 <- glm(cbind(lex.Xst=="IS",lex.dur) ~sex+age.c+Hypertension+
                Hyperlipidemia+psychiatric+dementia+cancer+
                anyvasc+ALKO+Bleeding+stroke+LiverVT+RenalVT+HF+Diabetes+per.c,
              data=tmp.dt3,family="poisreg")


round(ci.exp(tmp.m1),3)

tmp.m2 <- update(tmp.m1, ~ .+Diabetes:per.c)

round(ci.exp(tmp.m2),3)


sink(file="IRRTulosISallaftercohort.html")

knitr::kable(round(ci.exp(tmp.m1),3),caption="IRR from Poisson regression model",format="html")
knitr::kable(round(ci.exp(tmp.m2),3),caption="IRR from Poisson regression model",format="html")

sink()



###### New code from Jari, age as continuous######

#------------------------------
# Age as continuous
# 21-10-2024
#------------------------------

boxesLx(tmp.dt3,prop.penwidth = TRUE,scale.Y = 1000,show.loop = FALSE,show.persons = TRUE)

summary(tmp.dt3$age)
trunc(quantile(tmp.dt3$age,c(0:4)/4))
trunc(quantile(tmp.dt3$age,c(0:3)/3))

trunc(quantile(tmp.dt3$age,c(0:10)/10))

tmp.m1.agejatkDM <- glm(cbind(lex.Xst=="IS",lex.dur) ~ sex+ns(age,knots = kn.age)+Hypertension+
                          Hyperlipidemia+psychiatric+dementia+cancer+
                          anyvasc+ALKO+Bleeding+stroke+LiverVT+RenalVT+HF+Diabetes+per.c,
                        data=tmp.dt3,family="poisreg")

tmp.m1.agejatk.1DM <-update(tmp.m1.agejatkDM,~.+Diabetes:ns(age,knots = kn.age))
anova(tmp.m1.agejatkDM,tmp.m1.agejatk.1DM, test="Chisq")


###### Heart failure####

# Base model without interaction
tmp.m1.agejatkHF <- glm(cbind(lex.Xst == "IS", lex.dur) ~  sex + ns(age, knots = kn.age) +
                          Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                          ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                        data = tmp.dt3, family = "poisreg")

# Model with age × anyvasc interaction
tmp.m1.agejatk.1HF <- update(tmp.m1.agejatkDM, ~ . + HF:ns(age, knots = kn.age))

# Compare models
anova(tmp.m1.agejatkHF, tmp.m1.agejatk.1HF, test = "Chisq")

# Data for prediction
tmp.dfHF <- with(tmp.dt3,
                 expand.grid(
                   sex = sort(unique(sex))[1],
                   per.c = sort(unique(per.c))[1],
                   Hypertension = sort(unique(Hypertension))[1],
                   Diabetes = sort(unique(Diabetes))[1],
                   Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                   psychiatric = sort(unique(psychiatric))[1],
                   dementia = sort(unique(dementia))[1],
                   cancer = sort(unique(cancer))[1],
                   ALKO = sort(unique(ALKO))[1],
                   Bleeding = sort(unique(Bleeding))[1],
                   stroke = sort(unique(stroke))[1],
                   LiverVT = sort(unique(LiverVT))[1],
                   RenalVT = sort(unique(RenalVT))[1],
                   anyvasc = sort(unique(anyvasc))[1],
                   age = seq(from = 20, to = 107, length = 87),
                   HF = sort(unique(HF))))

# Model matrix including age × anyvasc interaction
tmp.mtrHF <- model.matrix(~  sex + ns(age, knots = kn.age) + Hypertension + Diabetes + 
                            Hyperlipidemia + psychiatric + dementia + cancer + ALKO + Bleeding +
                            stroke + LiverVT + RenalVT + HF + anyvasc + per.c + 
                            ns(age, knots = kn.age):HF,
                          data = tmp.dfHF)

# Contrast for anyvasc == "yes"
apu.allHF <- data.frame(ci.exp(tmp.m1.agejatk.1HF,
                               ctr.mat = tmp.mtrHF[tmp.dfHF$HF == "yes", ] -
                                 tmp.mtrHF[tmp.dfHF$HF != "yes", ]))
colnames(apu.allHF)[1:3] <- c("MRR", "MRR.lo", "MRR.hi")
apu.allHF$age <- tmp.dfHF$age[tmp.dfHF$HF == "yes"]

# Plot

# Load ColorBrewer pastel palette
pastel_colors <- RColorBrewer::brewer.pal(n = 3, name = "Set1")

contplotHFNOOAC <- ggplot(apu.allHF, aes(x = age, y = MRR)) +
  geom_ribbon(aes(ymin = MRR.lo, ymax = MRR.hi),
              fill = pastel_colors[2], alpha = 0.3) +
  geom_line(color = pastel_colors[1], size = 1.2) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", size = 0.6) +
  scale_y_continuous(breaks = seq(0, 5, by = 1)) +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100)) +
  labs(
    x = "Age (years)",
    y = "Adjusted incidence rate ratio",
    title = "Heart failure vs. no heart failure"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )

print(contplotHFNOOAC)




# Define age spline knots
#kn.age <- c(65, 74, 82)

# Make sure stroke is a factor
tmp.dt3$stroke <- factor(tmp.dt3$stroke)

# Fit base model with age as a spline (no interaction)
tmp.m1.ageOnly <- glm(cbind(lex.Xst == "IS", lex.dur) ~ 
                        sex + ns(age, knots = kn.age) +
                        Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                        ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                      data = tmp.dt3, family = "poisreg")

# Create prediction dataset (fix covariates to baseline/first level)
tmp.dfAge <- with(tmp.dt3,
                  expand.grid(
                    sex = sort(unique(sex))[1],
                    per.c = sort(unique(per.c))[1],
                    Hypertension = sort(unique(Hypertension))[1],
                    Diabetes = sort(unique(Diabetes))[1],
                    Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                    psychiatric = sort(unique(psychiatric))[1],
                    dementia = sort(unique(dementia))[1],
                    cancer = sort(unique(cancer))[1],
                    ALKO = sort(unique(ALKO))[1],
                    Bleeding = sort(unique(Bleeding))[1],
                    stroke = sort(unique(stroke))[1],
                    LiverVT = sort(unique(LiverVT))[1],
                    RenalVT = sort(unique(RenalVT))[1],
                    HF = sort(unique(HF))[1],
                    anyvasc = sort(unique(anyvasc))[1],
                    age = seq(from = 20, to = 107, length = 87)))

# Build model matrix
tmp.mtrAge <- model.matrix(~  sex + ns(age, knots = kn.age) +
                             Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                             ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                           data = tmp.dfAge)

# Define reference age and build contrast matrix
age.ref <- 65
ref.row <- which.min(abs(tmp.dfAge$age - age.ref))
ctr.mat <- sweep(tmp.mtrAge, 2, tmp.mtrAge[ref.row, ])

# Get IRR (vs age 65) with CIs
apu.allAge <- data.frame(ci.exp(tmp.m1.ageOnly, ctr.mat = ctr.mat))
colnames(apu.allAge)[1:3] <- c("IRR", "IRR.lo", "IRR.hi")
apu.allAge$age <- tmp.dfAge$age

# Plot the result
contplotIRRageNOOAC <- ggplot(apu.allAge, aes(x = age, y = IRR)) +
  geom_ribbon(aes(ymin = IRR.lo, ymax = IRR.hi), fill = "skyblue", alpha = 0.3) +
  geom_line(color = "blue", size = 1) +
  geom_hline(yintercept = 1, linetype = 3, color = "black") +
  geom_vline(xintercept = 65, linetype = 2, color = "red") +
  labs(y = "IRR (vs age 65)", x = "Age (years)", 
       title = "Age-specific IRR for Stroke (IS Outcome), Ref: Age 65") +
  theme_minimal() +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100))

# Print plot
print(contplotIRRageNOOAC)



# 1. Define spline knots
#kn.age <- c(65, 74, 82)

# 2. Fit unadjusted Poisson model with only age
model_unadj_age <- glm(cbind(lex.Xst == "IS", lex.dur) ~ ns(age, knots = kn.age),
                       data = tmp.dt3, family = "poisreg")

# 3. Create prediction dataset with only age
tmp.dfAge <- data.frame(age = seq(from = 20, to = 107, length.out = 87))

# 4. Build model matrix with only age spline
tmp.mtrAge <- model.matrix(~ ns(age, knots = kn.age), data = tmp.dfAge)

# 5. Define reference row (age 65)
age.ref <- 65
ref.row <- which.min(abs(tmp.dfAge$age - age.ref))

# 6. Contrast matrix (subtract reference row)
ctr.mat <- sweep(tmp.mtrAge, 2, tmp.mtrAge[ref.row, ])

# 7. Get IRRs (vs age 65) and CIs
apu.allAge <- data.frame(ci.exp(model_unadj_age, ctr.mat = ctr.mat))
colnames(apu.allAge)[1:3] <- c("IRR", "IRR.lo", "IRR.hi")
apu.allAge$age <- tmp.dfAge$age

# 8. Plot
contplotIRRage_unadjNOOAC <- ggplot(apu.allAge, aes(x = age, y = IRR)) +
  geom_ribbon(aes(ymin = IRR.lo, ymax = IRR.hi), fill = "gray70", alpha = 0.3) +
  geom_line(color = "black", size = 1) +
  geom_hline(yintercept = 1, linetype = 3, color = "black") +
  geom_vline(xintercept = 65, linetype = 2, color = "red") +
  labs(y = "Unadjusted IRR (vs age 65)", x = "Age (years)", 
       title = "Unadjusted IRR for Stroke (IS Outcome) by Age") +
  theme_minimal() +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100))

# 9. Print
print(contplotIRRage_unadjNOOAC)



####ABSOLUTE RATE DIFFERENCES#####

# 1. Prediction grid: vary HF
tmp.dfHF <- with(tmp.dt3,
                 expand.grid(
                   sex = sort(unique(sex))[1],
                   per.c = sort(unique(per.c))[1],
                   Hypertension = sort(unique(Hypertension))[1],
                   Diabetes = sort(unique(Diabetes))[1],
                   Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                   psychiatric = sort(unique(psychiatric))[1],
                   dementia = sort(unique(dementia))[1],
                   cancer = sort(unique(cancer))[1],
                   ALKO = sort(unique(ALKO))[1],
                   Bleeding = sort(unique(Bleeding))[1],
                   stroke = sort(unique(stroke))[1],
                   LiverVT = sort(unique(LiverVT))[1],
                   RenalVT = sort(unique(RenalVT))[1],
                   HF = sort(unique(HF)),
                   anyvasc = sort(unique(anyvasc))[1],
                   age = seq(from = 20, to = 107, length = 87)))

# 2. Predict from model (assumes HF × age interaction is included)
pred_all <- predict(tmp.m1.agejatk.1HF, newdata = tmp.dfHF, type = "link", se.fit = TRUE)

# 3. Subset predictions: HF yes vs no
pred_yes <- pred_all
pred_no <- pred_all

pred_yes$fit    <- pred_all$fit[tmp.dfHF$HF == "yes"]
pred_yes$se.fit <- pred_all$se.fit[tmp.dfHF$HF == "yes"]

pred_no$fit     <- pred_all$fit[tmp.dfHF$HF == "no"]
pred_no$se.fit  <- pred_all$se.fit[tmp.dfHF$HF == "no"]

# 4. ARD calculation (per 100 PY)
rate_yes <- exp(pred_yes$fit)
rate_no  <- exp(pred_no$fit)

rate_diff <- 100 * (rate_yes - rate_no)
rate_diff_se <- 100 * sqrt((rate_yes * pred_yes$se.fit)^2 + (rate_no * pred_no$se.fit)^2)

# 5. Combine into data frame
ard.df <- data.frame(
  age = tmp.dfHF$age[tmp.dfHF$HF == "yes"],
  rate_diff = rate_diff,
  lo = rate_diff - 1.96 * rate_diff_se,
  hi = rate_diff + 1.96 * rate_diff_se
)

# 6. Plot

# Use Set1 colors (1st and 2nd for line and fill)
set1_colors <- brewer.pal(n = 3, name = "Set1")

plot_ard_HFNOOAC <- ggplot(ard.df, aes(x = age, y = rate_diff)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = set1_colors[2], alpha = 0.3) +
  geom_line(color = set1_colors[1], size = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", size = 0.6) +
  coord_cartesian(xlim = c(40, 100), ylim = c(-2, 4),) +
  scale_y_continuous(breaks = seq(-2, 4, by = 1)) +
  labs(
    x = "Age (years)",
    y = "Rate difference (events per 100 patient-years)",
    title = "Heart failure vs. no heart failure"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )


print(plot_ard_HFNOOAC)




library(splines)
library(ggplot2)



# 1. Define spline knots for age
#kn.age <- c(65, 74, 82)

# 2. Fit the same base model (age as spline, no interactions)
tmp.m1.ageOnly <- glm(cbind(lex.Xst == "IS", lex.dur) ~ 
                        sex + ns(age, knots = kn.age) +
                        Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                        ALKO + Bleeding + stroke + LiverVT + RenalVT + HF + anyvasc + per.c,
                      data = tmp.dt3, family = "poisreg")

# 3. Create new dataset with age varying and other covariates fixed
tmp.dfAge <- with(tmp.dt3,
                  expand.grid(
                    sex = sort(unique(sex))[1],
                    per.c = sort(unique(per.c))[1],
                    Hypertension = sort(unique(Hypertension))[1],
                    Diabetes = sort(unique(Diabetes))[1],
                    Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                    psychiatric = sort(unique(psychiatric))[1],
                    dementia = sort(unique(dementia))[1],
                    cancer = sort(unique(cancer))[1],
                    ALKO = sort(unique(ALKO))[1],
                    Bleeding = sort(unique(Bleeding))[1],
                    stroke = sort(unique(stroke))[1],
                    LiverVT = sort(unique(LiverVT))[1],
                    RenalVT = sort(unique(RenalVT))[1],
                    HF = sort(unique(HF))[1],
                    anyvasc = sort(unique(anyvasc))[1],
                    age = seq(from = 20, to = 107, length = 87)))

# 4. Predict from model on new data
pred_age <- predict(tmp.m1.ageOnly, newdata = tmp.dfAge, type = "link", se.fit = TRUE)

# 5. Convert from log(rate) to rate per 100 person-years
rate <- 100 * exp(pred_age$fit)
rate_lo <- 100 * exp(pred_age$fit - 1.96 * pred_age$se.fit)
rate_hi <- 100 * exp(pred_age$fit + 1.96 * pred_age$se.fit)

# 6. Combine to data frame
rate.df <- data.frame(
  age = tmp.dfAge$age,
  rate = rate,
  rate_lo = rate_lo,
  rate_hi = rate_hi
)

# 7. Plot
plot_abs_rateNOOAC <- ggplot(rate.df, aes(x = age, y = rate)) +
  geom_ribbon(aes(ymin = rate_lo, ymax = rate_hi), fill = "orange", alpha = 0.3) +
  geom_line(color = "darkorange", size = 1) +
  labs(y = "Adjusted Rate (per 100 PY)", x = "Age (years)",
       title = "Adjusted Absolute Incidence Rate by Age") +
  theme_minimal() +
  coord_cartesian(xlim = c(40, 100))

print(plot_abs_rateNOOAC)

library(splines)
library(ggplot2)

# 1. Define spline knots
kn.age <- c(65, 74)

# 2. Fit unadjusted Poisson model with only age (as spline)
model_unadj <- glm(cbind(lex.Xst == "IS", lex.dur) ~ ns(age, knots = kn.age),
                   data = tmp.dt3, family = "poisreg")

# 3. Create prediction data frame for a range of ages
pred_df <- data.frame(age = seq(from = 20, to = 107, length.out = 87))

# 4. Predict from model
pred <- predict(model_unadj, newdata = pred_df, type = "link", se.fit = TRUE)

# 5. Transform to incidence rates per 100 PY
pred_df$rate <- 100 * exp(pred$fit)
pred_df$lo <- 100 * exp(pred$fit - 1.96 * pred$se.fit)
pred_df$hi <- 100 * exp(pred$fit + 1.96 * pred$se.fit)



# Use pastel_colors[1] colors from ColorBrewer
pastel_colors <- brewer.pal(1, "Set1")

# Create the plot (without annotate)
plot_unadj_rateNOOAC <- ggplot(pred_df, aes(x = age, y = rate)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = pastel_colors[2], alpha = 0.3) +
  geom_line(color = pastel_colors[1], size = 1.2) +
  
  coord_cartesian(xlim = c(40, 100),ylim = c(0, 6)) +
  labs(
    title = "Follow-up without anticoagulation",
    x = "Age (years)",
    y = "Crude rate per 100 patient-years"
  ) +
  theme_minimal(base_family = "sans") +  # fallback font
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 14),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    plot.caption = element_text(size = 10, color = "gray40", hjust = 1),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )

# Print the plot
print(plot_unadj_rateNOOAC)

#### Creating figures####

# Define spline knots for age (continuous modeling)
kn.age<-c(65 , 80 , 83)

library(gridExtra)

# 1st Figure: 1 row, 2 columns
fig1 <- grid.arrange(plot_unadj_rate, plot_unadj_rateNOOAC, ncol = 2)
ggsave("figure1_unadj_rates.pdf", fig1, width = 12, height = 6)

# 2nd Figure: HF adjusted IRR
fig2 <- contplotHF
ggsave("figure2_IRR_adjusted.pdf", fig2, width = 12, height = 10)

# 3rd Figure: HF NOOAC IRR
fig3 <- contplotHFNOOAC
ggsave("figure3_IRR_NO_OAC.pdf", fig3, width = 12, height = 10)

# 4th Figure: HF ARD plot
fig4 <- plot_ard_HF
ggsave("figure4_ARD_adjusted.pdf", fig4, width = 12, height = 10)

# 5th Figure: HF ARD NOOAC
fig5 <- plot_ard_HFNOOAC
ggsave("figure5_ARD_NO_OAC.pdf", fig5, width = 12, height = 10)

fig6 <- contplotIRRage_unadj

# Save the figure to PDF
ggsave("figure6_UnadjustedIRR_allfollowup.pdf", fig6, width = 9, height = 7.5)




####without stroke####


# Subset: only patients with no stroke
no_stroke_data <- tmp.dt3_withOAC[tmp.dt3_withOAC$stroke == "no", ]

no_stroke_data$lex.Cst<-droplevels(no_stroke_data$lex.Cst)

tmp.m1.agejatkDM <- glm(cbind(lex.Xst=="IS",lex.dur) ~ lex.Cst+sex+ns(age,knots = kn.age)+Hypertension+
                          Hyperlipidemia+psychiatric+dementia+cancer+
                          anyvasc+ALKO+Bleeding+LiverVT+RenalVT+HF+Diabetes+per.c,
                        data=no_stroke_data,family="poisreg")

tmp.m1.agejatk.1DM <-update(tmp.m1.agejatkDM,~.+Diabetes:ns(age,knots = kn.age))

###### Heart failure####

# Drop unused levels
no_stroke_data$lex.Cst <- droplevels(no_stroke_data$lex.Cst)

# Base model without interaction
tmp.m1.agejatkHF <- glm(cbind(lex.Xst == "IS", lex.dur) ~ lex.Cst + sex + ns(age, knots = kn.age) +
                          Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                          ALKO + Bleeding + LiverVT + RenalVT + HF + anyvasc + per.c,
                        data = no_stroke_data, family = "poisreg")

# Model with age × anyvasc interaction
tmp.m1.agejatk.1HF <- update(tmp.m1.agejatkDM, ~ . + HF:ns(age, knots = kn.age))

# Compare models
anova(tmp.m1.agejatkHF, tmp.m1.agejatk.1HF, test = "Chisq")

# Data for prediction
tmp.dfHF <- with(no_stroke_data,
                 expand.grid(lex.Cst = sort(unique(lex.Cst)),
                             sex = sort(unique(sex))[1],
                             per.c = sort(unique(per.c))[1],
                             Hypertension = sort(unique(Hypertension))[1],
                             Diabetes = sort(unique(Diabetes))[1],
                             Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                             psychiatric = sort(unique(psychiatric))[1],
                             dementia = sort(unique(dementia))[1],
                             cancer = sort(unique(cancer))[1],
                             ALKO = sort(unique(ALKO))[1],
                             Bleeding = sort(unique(Bleeding))[1],
                             
                             LiverVT = sort(unique(LiverVT))[1],
                             RenalVT = sort(unique(RenalVT))[1],
                             anyvasc = sort(unique(anyvasc))[1],
                             age = seq(from = 20, to = 107, length = 87),
                             HF = sort(unique(HF))))

# Model matrix including age × anyvasc interaction
tmp.mtrHF <- model.matrix(~ lex.Cst + sex + ns(age, knots = kn.age) + Hypertension + Diabetes +
                            Hyperlipidemia + psychiatric + dementia + cancer + ALKO + Bleeding +
                            LiverVT + RenalVT + HF + anyvasc + per.c +
                            ns(age, knots = kn.age):HF,
                          data = tmp.dfHF)

# Contrast for anyvasc == "yes"
apu.allHF <- data.frame(ci.exp(tmp.m1.agejatk.1HF,
                               ctr.mat = tmp.mtrHF[tmp.dfHF$HF == "yes", ] -
                                 tmp.mtrHF[tmp.dfHF$HF != "yes", ]))
colnames(apu.allHF)[1:3] <- c("MRR", "MRR.lo", "MRR.hi")
apu.allHF$age <- tmp.dfHF$age[tmp.dfHF$HF == "yes"]

# Plot

contplotHFnostroke <- ggplot(apu.allHF, aes(x = age, y = MRR)) +
  geom_ribbon(aes(ymin = MRR.lo, ymax = MRR.hi),
              fill = pastel_colors[2], alpha = 0.3) +
  geom_line(color = pastel_colors[1], size = 1.2) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", size = 0.6) +
  scale_y_continuous(breaks = seq(0, 5, by = 1)) +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100)) +
  labs(
    x = "Age (years)",
    y = "Adjusted incidence rate ratio",
    title = "Heart failure vs. no heart failure"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )



print(contplotHFnostroke)


# Load necessary libraries


# Define age spline knots
#kn.age <- c(65, 74, 82)

# Drop unused levels for event status
no_stroke_data$lex.Cst <- droplevels(no_stroke_data$lex.Cst)

# Make sure stroke is a factor
no_stroke_data$stroke <- factor(no_stroke_data$stroke)

# Fit base model with age as a spline (no interaction)
tmp.m1.ageOnly <- glm(cbind(lex.Xst == "IS", lex.dur) ~
                        lex.Cst + sex + ns(age, knots = kn.age) +
                        Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                        ALKO + Bleeding + LiverVT + RenalVT + HF + anyvasc + per.c,
                      data = no_stroke_data, family = "poisreg")

# Create prediction dataset (fix covariates to baseline/first level)
tmp.dfAge <- with(no_stroke_data,
                  expand.grid(lex.Cst = sort(unique(lex.Cst))[2],
                              sex = sort(unique(sex))[1],
                              per.c = sort(unique(per.c))[1],
                              Hypertension = sort(unique(Hypertension))[1],
                              Diabetes = sort(unique(Diabetes))[1],
                              Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                              psychiatric = sort(unique(psychiatric))[1],
                              dementia = sort(unique(dementia))[1],
                              cancer = sort(unique(cancer))[1],
                              ALKO = sort(unique(ALKO))[1],
                              Bleeding = sort(unique(Bleeding))[1],
                              
                              LiverVT = sort(unique(LiverVT))[1],
                              RenalVT = sort(unique(RenalVT))[1],
                              HF = sort(unique(HF))[1],
                              anyvasc = sort(unique(anyvasc))[1],
                              age = seq(from = 20, to = 107, length = 87)))

# Build model matrix
tmp.mtrAge <- model.matrix(~ lex.Cst + sex + ns(age, knots = kn.age) +
                             Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                             ALKO + Bleeding + LiverVT + RenalVT + HF + anyvasc + per.c,
                           data = tmp.dfAge)

# Define reference age and build contrast matrix
age.ref <- 65
ref.row <- which.min(abs(tmp.dfAge$age - age.ref))
ctr.mat <- sweep(tmp.mtrAge, 2, tmp.mtrAge[ref.row, ])

# Get IRR (vs age 65) with CIs
apu.allAge <- data.frame(ci.exp(tmp.m1.ageOnly, ctr.mat = ctr.mat))
colnames(apu.allAge)[1:3] <- c("IRR", "IRR.lo", "IRR.hi")
apu.allAge$age <- tmp.dfAge$age

# Plot the result
library(RColorBrewer)
set1_colors <- brewer.pal(n = 3, name = "Set1")  # Red, Blue, Green

contplotIRRageno_stroke_data <- ggplot(apu.allAge, aes(x = age, y = IRR)) +
  geom_ribbon(aes(ymin = IRR.lo, ymax = IRR.hi), fill = set1_colors[2], alpha = 0.3) +  # Blue ribbon
  geom_line(color = set1_colors[1], size = 1.2) +  # Red line
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", size = 0.6) +
  geom_vline(xintercept = 65, linetype = "dotted", color = "red", size = 0.8) +
  labs(
    y = "IRR (vs age 65)",
    x = "Age (years)",
    title = "Age-specific IRR for Stroke (IS Outcome), Ref: Age 65"
  ) +
  scale_y_continuous(breaks = seq(0, 5, 1)) +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100)) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )


# Print plot
print(contplotIRRageno_stroke_data)



# 1. Define spline knots
#kn.age <- c(65, 74, 82)

# 2. Fit unadjusted Poisson model with only age
model_unadj_age <- glm(cbind(lex.Xst == "IS", lex.dur) ~ ns(age, knots = kn.age),
                       data = no_stroke_data, family = "poisreg")

# 3. Create prediction dataset with only age
tmp.dfAge <- data.frame(age = seq(from = 20, to = 107, length.out = 87))

# 4. Build model matrix with only age spline
tmp.mtrAge <- model.matrix(~ ns(age, knots = kn.age), data = tmp.dfAge)

# 5. Define reference row (age 65)
age.ref <- 65
ref.row <- which.min(abs(tmp.dfAge$age - age.ref))

# 6. Contrast matrix (subtract reference row)
ctr.mat <- sweep(tmp.mtrAge, 2, tmp.mtrAge[ref.row, ])

# 7. Get IRRs (vs age 65) and CIs
apu.allAge <- data.frame(ci.exp(model_unadj_age, ctr.mat = ctr.mat))
colnames(apu.allAge)[1:3] <- c("IRR", "IRR.lo", "IRR.hi")
apu.allAge$age <- tmp.dfAge$age

# 8. Plot
contplotIRRage_unadjno_stroke_data <-  ggplot(apu.allAge, aes(x = age, y = IRR)) +
  geom_ribbon(aes(ymin = IRR.lo, ymax = IRR.hi), fill = set1_colors[2], alpha = 0.3) +  # Blue ribbon
  geom_line(color = set1_colors[1], size = 1.2) +  # Red line
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray40", size = 0.6) +
  geom_vline(xintercept = 65, linetype = "dotted", color = "red", size = 0.8) +
  labs(
    y = "Incidence rate ratio (vs. age 65)",
    x = "Age (years)",
    title = "Incidence rate ratio (age of 65 years as reference)"
  ) +
  scale_y_continuous(breaks = seq(0, 5, 1)) +
  coord_cartesian(ylim = c(0, 5), xlim = c(40, 100)) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )
# 9. Print
print(contplotIRRage_unadjno_stroke_data)



####ABSOLUTE RATE DIFFERENCES#####



# 1. Define spline knots for age
#kn.age <- c(65, 74, 82)

# 2. Fit the same base model (age as spline, no interactions)
tmp.m1.ageOnly <- glm(cbind(lex.Xst == "IS", lex.dur) ~
                        lex.Cst + sex + ns(age, knots = kn.age) +
                        Hypertension + Diabetes + Hyperlipidemia + psychiatric + dementia + cancer +
                        ALKO + Bleeding + LiverVT + RenalVT + HF + anyvasc + per.c,
                      data = no_stroke_data, family = "poisreg")

# 3. Create new dataset with age varying and other covariates fixed
tmp.dfAge <- with(no_stroke_data,
                  expand.grid(lex.Cst = sort(unique(lex.Cst))[1],
                              sex = sort(unique(sex))[1],
                              per.c = sort(unique(per.c))[1],
                              Hypertension = sort(unique(Hypertension))[1],
                              Diabetes = sort(unique(Diabetes))[1],
                              Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                              psychiatric = sort(unique(psychiatric))[1],
                              dementia = sort(unique(dementia))[1],
                              cancer = sort(unique(cancer))[1],
                              ALKO = sort(unique(ALKO))[1],
                              Bleeding = sort(unique(Bleeding))[1],
                              
                              LiverVT = sort(unique(LiverVT))[1],
                              RenalVT = sort(unique(RenalVT))[1],
                              HF = sort(unique(HF))[1],
                              anyvasc = sort(unique(anyvasc))[1],
                              age = seq(from = 20, to = 107, length = 87)))

# 4. Predict from model on new data
pred_age <- predict(tmp.m1.ageOnly, newdata = tmp.dfAge, type = "link", se.fit = TRUE)

# 5. Convert from log(rate) to rate per 100 person-years
rate <- 100 * exp(pred_age$fit)
rate_lo <- 100 * exp(pred_age$fit - 1.96 * pred_age$se.fit)
rate_hi <- 100 * exp(pred_age$fit + 1.96 * pred_age$se.fit)

# 6. Combine to data frame
rate.df <- data.frame(
  age = tmp.dfAge$age,
  rate = rate,
  rate_lo = rate_lo,
  rate_hi = rate_hi
)

# 7. Plot
plot_abs_rateno_stroke_data <- ggplot(rate.df, aes(x = age, y = rate)) +
  geom_ribbon(aes(ymin = rate_lo, ymax = rate_hi), fill = "orange", alpha = 0.3) +
  geom_line(color = "darkorange", size = 1) +
  labs(y = "Adjusted Rate (per 100 PY)", x = "Age (years)",
       title = "Adjusted Absolute Incidence Rate by Age") +
  theme_minimal() +
  coord_cartesian(xlim = c(40, 100))

print(plot_abs_rateno_stroke_data)


# 1. Define spline knots
#kn.age <- c(65, 74, 82)

# 2. Fit unadjusted Poisson model with only age (as spline)
model_unadj <- glm(cbind(lex.Xst == "IS", lex.dur) ~ ns(age, knots = kn.age),
                   data = no_stroke_data, family = "poisreg")

# 3. Create prediction data frame for a range of ages
pred_df <- data.frame(age = seq(from = 20, to = 107, length.out = 200))

# 4. Predict from model
pred <- predict(model_unadj, newdata = pred_df, type = "link", se.fit = TRUE)

# 5. Transform to incidence rates per 100 PY
pred_df$rate <- 100 * exp(pred$fit)
pred_df$lo <- 100 * exp(pred$fit - 1.96 * pred$se.fit)
pred_df$hi <- 100 * exp(pred$fit + 1.96 * pred$se.fit)

# 6. Plot
plot_unadj_rateno_stroke_data <- ggplot(pred_df, aes(x = age, y = rate)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = pastel_colors[2], alpha = 0.3) +
  geom_line(color = pastel_colors[1], size = 1.2) +
  
  coord_cartesian(xlim = c(40, 100),ylim = c(0, 6)) +
  labs(
    title = "Entire follow-up",
    x = "Age (years)",
    y = "Crude rate per 100 patient-years"
  ) +
  theme_minimal(base_family = "sans") +  # fallback font
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    plot.subtitle = element_text(size = 14),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    plot.caption = element_text(size = 10, color = "gray40", hjust = 1),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )

plot_unadj_rateno_stroke_data




# 1. Prediction grid: vary HF
tmp.dfHF <- with(no_stroke_data,
                 expand.grid(lex.Cst = sort(unique(lex.Cst))[1],
                             sex = sort(unique(sex))[1],
                             per.c = sort(unique(per.c))[1],
                             Hypertension = sort(unique(Hypertension))[1],
                             Diabetes = sort(unique(Diabetes))[1],
                             Hyperlipidemia = sort(unique(Hyperlipidemia))[1],
                             psychiatric = sort(unique(psychiatric))[1],
                             dementia = sort(unique(dementia))[1],
                             cancer = sort(unique(cancer))[1],
                             ALKO = sort(unique(ALKO))[1],
                             Bleeding = sort(unique(Bleeding))[1],
                             
                             LiverVT = sort(unique(LiverVT))[1],
                             RenalVT = sort(unique(RenalVT))[1],
                             HF = sort(unique(HF)),
                             anyvasc = sort(unique(anyvasc))[1],
                             age = seq(from = 20, to = 107, length = 87)))

# 2. Predict from model (assumes HF × age interaction is included)
pred_all <- predict(tmp.m1.agejatk.1HF, newdata = tmp.dfHF, type = "link", se.fit = TRUE)

# 3. Subset predictions: HF yes vs no
pred_yes <- pred_all
pred_no <- pred_all

pred_yes$fit    <- pred_all$fit[tmp.dfHF$HF == "yes"]
pred_yes$se.fit <- pred_all$se.fit[tmp.dfHF$HF == "yes"]

pred_no$fit     <- pred_all$fit[tmp.dfHF$HF == "no"]
pred_no$se.fit  <- pred_all$se.fit[tmp.dfHF$HF == "no"]

# 4. ARD calculation (per 100 PY)
rate_yes <- exp(pred_yes$fit)
rate_no  <- exp(pred_no$fit)

rate_diff <- 100 * (rate_yes - rate_no)
rate_diff_se <- 100 * sqrt((rate_yes * pred_yes$se.fit)^2 + (rate_no * pred_no$se.fit)^2)

# 5. Combine into data frame
ard.df <- data.frame(
  age = tmp.dfHF$age[tmp.dfHF$HF == "yes"],
  rate_diff = rate_diff,
  lo = rate_diff - 1.96 * rate_diff_se,
  hi = rate_diff + 1.96 * rate_diff_se
)

# 6. Plot
plot_ard_HFno_stroke_data <- ggplot(ard.df, aes(x = age, y = rate_diff)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = set1_colors[2], alpha = 0.3) +
  geom_line(color = set1_colors[1], size = 1.2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", size = 0.6) +
  coord_cartesian(xlim = c(40, 100), ylim = c(-2, 4),) +
  scale_y_continuous(breaks = seq(-2, 4, by = 1)) +
  labs(
    x = "Age (years)",
    y = "Rate difference (events per 100 patient-years)",
    title = "Heart failure vs. no heart failure"
  ) +
  theme_minimal(base_family = "sans") +
  theme(
    text = element_text(color = "gray10"),
    plot.title = element_text(size = 15, face = "bold"),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 13),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )


print(contplotHFnostroke)


print(plot_ard_HFno_stroke_data)


# 2nd Figure: HF IRR no stroke
fig7 <- contplotHFnostroke
ggsave("figure7_IRR_adjusted_no_stroke.pdf", fig7, width = 12, height = 10)

# 3rd Figure: HF ARD no stroke
fig8 <- plot_ard_HFno_stroke_data
ggsave("figure8_ard_no_stroke.pdf", fig8, width = 12, height = 10)
