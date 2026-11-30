#This script can be used to investigate generic model behavior based on generic artificial data
#stored to 'yourdata'

###################################
##Set correct working directory
###################################
#setwd("")

######################################
##Required packages
######################################
packages <- c("seacarb","readxl","ggplot2","dplyr")
lapply(packages, require, character.only = TRUE)

################################################################################
##Create artificial data 
##In this example CO2 and PFD are varying, and the other parameters are constant
################################################################################
co2_vec=seq(1,40,by=1)

Vcell=c(1e-10)

PFD_vec=c(50,100,150)

Temp=18                   #Deg. Celsius
sal=35                    #PSU
pH=8                      #pH
r1=1e-8                   #mol/cm3/s
daylight=24               #h
species="E. huxleyi"      #Species-specific parameter settings

yourdata=expand.grid(co2=co2_vec,Vcell=Vcell,PFD=PFD_vec,Temp=Temp,sal=sal,pH=pH,r1=r1,daylight=daylight,species=species)

########################################
##run model and save results in df_model
########################################
source("Carbon flux and isotope model.R")
df_model=solver_model(yourdata)


###################################
##Plot model output
###################################

output=ggplot()+
  theme_bw()+
  ylim(0,26.7)+
  xlim(0,90)+
  geom_point(data=df_model,aes(x=Ce*1e9,y=eps,color=as.factor(PFD),shape='Model'),size=4)+
  xlab(expression(CO[2~"("*aq*")"]*" (μmol/L)"))+
  ylab(expression(epsilon[p]~"(‰)"))+
  scale_shape_manual(name="Data from:",values = c("Model" = 18, "Culture" = 1))+
  scale_color_viridis_d(name=expression("PFD"~(μE~"m"^{-2}~"s"^{-1})))+
  theme(
    panel.grid = element_blank(),
    text = element_text(size = 15),
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    legend.position = c(0.85, 0.45),  # inside plot (x,y)
    legend.background = element_rect(fill = alpha("white", 0.7), colour = NA)
  )
print(output)
