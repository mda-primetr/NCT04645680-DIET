


## Load packages ---------------------
library(readxl)
library(dplyr)
library(ggplot2)



##############################################################################################
## Supplemental figure 1 A : Swimmer plot of intervention menu provided to each participant  ##
##############################################################################################

#import data -
menus <- read_excel("menu_sent_to_pts.xlsx")

# Define factor levels for participant ID and cohort
menus <- menus %>% mutate(on_studyid = factor(on_studyid, levels=1:49))
menus$cohort <- factor(menus$cohort, levels = c(2,3,1))

#Oder participants according to maximum follow-up duration by study duration
max_week <-tapply(menus$week_number, menus$on_studyid, max, na.rm=T)
menus$on_studyid <- factor( menus$on_studyid, levels = names(sort(max_week, decreasing = TRUE)))


# Attribute labels
labels_weeks <- c("1"="RI", "2"="W1", "3"="W2", "4"="W3","5"="W4", "6"="W5",
                  "7"="W6", "8"="W7", "9"="W8", "10"="W9", "11"="W10")



# swimmers plot showing the menu that was provided to each participant
# The plot is stratified by cohort and particiants are ordered according to the last week at which a menu was sent
# COlors represent the menus sent (control or high fiber
plot_menus_sent_bycohort <-
  ggplot(menus,
         aes(x=factor(week_number, levels = 1:11), y=on_studyid, fill=factor(menu_sent))) +
  geom_tile(height=0.8) +
  scale_y_discrete(limits = rev)+
  scale_x_discrete(labels=labels_weeks)+
  scale_fill_manual(values = c("20" = "#A2BF47", "30" = "#76993D","40" = "#466B2F","50" = "#214B28"),
                    labels = c("20g/d (control menu)", "30g/d (high fiber menu)", "40g/d (high fiber menu)", "50g/d (high fiber menu)"))+
  labs(fill="Weekly menu provided per protocol,
dietary fiber in g/d",
       x="Time",
       y="Patient ID")+
  theme(panel.grid = element_blank(),
        panel.background = element_blank(),
        strip.placement="outside",
        legend.box.margin =  margin(l=15))+ 
  facet_grid(cohort ~ .,
             scales = "free_y", 
             space = "free_y",
             switch = "y",
             labeller = labeller(cohort=c("1" = "Adjuvant", "2"="Neoadjuvant", "3"="Unresectable")))+
  coord_cartesian(clip = "off")

plot_menus_sent_bycohort


#export the plot
#ggsave("menu_send_suppfig_bycohort.svg", plot = plot_menus_sent_bycohort, width = 10, height=7)


