######
#subprograms

library(shiny)
library(shinyWidgets)
library(ggplot2)
library(tidyverse)
library(cowplot)
library(reshape2)
library(stringr)
library(RColorBrewer)
library(egg)
library(rebus.base)
library(DT)
library(svglite)
library(ggpubr)

#setwd("Y:/exchange/Marcus/PROMIS/newPROMISexplorer/App")

Data <- read.csv2("all_ShinyApp_Data.csv")

PP <- read.csv2("PPI_correlation_reduced.csv")

Metabolite_com <- droplevels(subset(Data, Feature == "Metabolite"))
Protein_com <- droplevels(subset(Data, Feature == "Protein"))

Protein_com$Max_2 <- NA
Protein_com$Max_2[which(str_detect(Protein_com$Max, ","))] <- as.integer(str_extract(
  Protein_com$Max[which(str_detect(Protein_com$Max, ","))], one_or_more(DGT)%R%END))
Protein_com$Max <- as.integer(str_extract(
  Protein_com$Max, START%R%one_or_more(DGT)))

######------------------------------------------------------------------------------------
separate_Peaks <- function(line, Peaks, minimal_considered_signal=0.05,
                           peak_downward_signal = 0.9,
                           peak_upward_signal = 0.3,
                           minimal_peak_signal = 0.2,
                           min_length_Peak = 3){
  if(any(Peaks==-5)){R <-NULL
  }else{
    
    ll <- rev(line)
    k <- which(ll>(minimal_considered_signal*max(ll)))
    di <- c(diff(ll)/ll[1:(length(ll)-1)],0)
    maxima <- which(diff(sign(diff(ll)))==-2)+1
    Frak<- data.frame(s1 =c(k[1], k[which(diff(k)>1)+1]),
                      e1 = c(k[which(diff(k)>1)], k[length(k)]))
    Frak$len <- Frak$e1 - Frak$s1+1
    Frak <- Frak[which(Frak$len>2),]
    Frak$maxima <- sapply(1:nrow(Frak), function(i)
      str_c(maxima[which(Frak$s1[i] <= maxima & Frak$e1[i] >= maxima)], 
            collapse = ", "))
    Frak$no_max <- sapply(1:nrow(Frak), function(i)
      sum(Frak$s1[i] <= maxima & Frak$e1[i] >= maxima))
    F0 <- Frak[which(Frak$no_max==1),]  
    
    for(i in which(Frak$no_max>1)){
      area <- Frak$s1[i]:Frak$e1[i]
      max_area<- ll[Frak$s1[i]]
      steigung <- TRUE
      new <- c()
      for(i2 in area[2:length(area)]){
        if(di[i2-1]>0 & steigung==TRUE){
          max_area<- ll[i2]
        }else if((ll[i2]/max_area) < peak_downward_signal & steigung==TRUE){
          steigung <- FALSE
        }else if(di[i2-1] > peak_upward_signal & steigung==FALSE){
          steigung <- TRUE
          new<-c(new, i2-1)
          max_area <- ll[i2]
        }}
      
      F1 <- data.frame(s1 = c(Frak$s1[i],new),
                       e1 = c(new, Frak$e1[i]),
                       len = NA, maxima = NA, no_max = 1)
      F1$len <- F1$e1-F1$s1+1 
      F1 <- F1[which(F1$len >2),]
      F0 <- rbind(F0,F1) 
    }
    if(nrow(F0)>0){
      F0$maxima <- sapply(1:nrow(F0), function(i)
        which(max(ll[F0$s1[i]:F0$e1[i]])==ll[F0$s1[i]:F0$e1[i]])+F0$s1[i]-1)
      F0$maxima_value <- ll[F0$maxima]
      
      F0 <- F0[which(F0$maxima_value> (minimal_peak_signal*max(ll)) &
                       F0$maxima!=1),]
      F0 <- F0 %>% arrange(maxima)
      if(nrow(F0)>0){
        R <- matrix(0, nrow = nrow(F0), ncol= length(ll))
        for(i in 1:nrow(F0)){
          R[i, F0$s1[i]:F0$e1[i]] <- ll[F0$s1[i]:F0$e1[i]]
          R[i,] <- rev(R[i,])
        }
        R <- as.data.frame(R)
      }else{R <- NULL}
    }else{R <- NULL}
  }
  return(R)
}


################################----------------------------------------------------------------------------
separate_Picture <- function(P, show_sd=TRUE, mono = 100){
  
  if(!any(str_detect(P$Name,"Peak"))){
    p1 <- ggplot(P, aes(x=x, y=y, group= Name, color=Name)) + geom_line(size=2)+
      scale_color_manual(values = "#0d0d0d")+
      xlab("Fraction") + ylab("Rel. abundance")+ guides(size = "none") +
      theme_bw()+
      theme(axis.text.x = element_text(angle = 45, hjust=1))
    
  }else{
    l <- length(unique(P$Name))
    col <- brewer.pal(max(l, 3),"Set3")[1:l]
    P$sl <- "A"
    P$sl[41:nrow(P)] <- "B"
    
    if(show_sd){
      D <- P[41:nrow(P),] %>%
        group_by(Name) %>%
        summarise(x1 = x[which(y==max(y, na.rm=TRUE))[1]], 
                  y1 = max(y, na.rm=TRUE)+ max(P$y_hi)*0.03)
      
      p1 <- ggplot(P, aes(x=x, y=y, group= Name, color=Name)) + 
        geom_ribbon(aes(ymax=y_hi, ymin=y_lo), size=0.1, 
                    fill="#0d0d0d", alpha=0.3, colour = NA)
      
    }else{
      D <- P[41:nrow(P),] %>%
        group_by(Name) %>%
        summarise(x1 = x[which(y==max(y, na.rm=TRUE))[1]], 
                  y1 = max(y, na.rm=TRUE)+ max(P$y)*0.03) 
      
      p1 <- ggplot(P, aes(x=x, y=y, group= Name, color=Name))
    }
    
    p1 <- p1 +
      geom_line(aes(size=sl))+
      scale_color_manual(values = c("#0d0d0d", col))+
      scale_size_manual(values = c(2, rep(1.3, l-1)))+
      #scale_x_discrete(labels= x2)+
      xlab("Fraction") + ylab("Rel. abundance")+ guides(size = "none") + 
      geom_point(data = D, aes(x = x1, y = y1), size = 4, shape= 18, color ="black") +
      theme_bw()+
      theme(axis.text.x = element_text(angle = 45, hjust=1, size =11),
            axis.text.y = element_text(size = 12),
            legend.title = element_blank(),
            legend.text = element_text(size=11)) +
      guides(color = guide_legend(override.aes = list(linewidth = 3)))
  }
  
  if(mono < 40){
    p1 <- p1 + 
      geom_vline(xintercept = mono, linewidth = 1.5, linetype = 2, color = "red")
  }
  return(p1)
}

elution_graph <- function(D, sd = TRUE, col = NULL){
  l <- length(unique(D$ID))
  if(is.null(col)){
    col <- c(brewer.pal(max(l, 3),"Set2"),brewer.pal(max(l, 3),"Set1"))[1:l]
  }
  
  if(sd){
    p1 <- ggplot(D, aes(x=x, y=y, group= ID, color=ID)) + 
      geom_ribbon(aes(ymax=y_hi, ymin=y_lo, fill=ID), size=0.1, 
                  alpha=0.3, colour = NA)+
      scale_fill_manual(values = col)
  }else{
    p1 <- ggplot(D, aes(x=x, y=y, group= ID, color=ID))
  }
  p1 <- p1 +
    geom_line(size = 2)+
    scale_color_manual(values = col)+
    xlab("Fraction") + ylab("Rel. abundance")+ guides(size = "none") + 
    theme_bw()+
    theme(axis.text.x = element_text(angle = 45, hjust=1, size =11),
          axis.text.y = element_text(size = 12),
          legend.title = element_blank(),
          legend.text = element_text(size=13), 
          axis.title = element_text(size = 14))+
    guides(color = guide_legend(override.aes = list(linewidth = 3)))
  
  return(p1)
}

P_list <- data.frame(Name=unique(as.character(Protein_com$Gen_name_com)))
P_list$nr <- str_extract(P_list$Name, repeated(DGT,4,4))
if(any(is.na(P_list$nr))){
  pl <- as.integer(max(P_list$nr, na.rm = TRUE)) 
  P_list$nr[which(is.na(P_list$nr))] <- (pl+1):(pl+sum(is.na(P_list$nr)))
}
P_list <- P_list %>% arrange(nr)
P_list <- P_list$Name
P_list[which(nchar(P_list)>100)] <- str_c(str_sub(P_list[which(nchar(P_list)>100)], 1,100),"...")
Protein_com$Name_dect <- Protein_com$Gen_name_com
Protein_com$Name_dect[which(nchar(Protein_com$Gen_name_com)>100)] <-str_c(str_sub(
  Protein_com$Name_dect[which(nchar(Protein_com$Gen_name_com)>100)], 1,100),"...")


q <- which(str_detect(colnames(Protein_com), START%R%"F"%R%one_or_more(DGT)%R%END))

x1 <- c(str_c(c(5.6, 4.9, 4.2, 3.6, 3.2, 2.7, 2.4, 2.0, 1.8, 1.5, 1.3, 1.1), " MDa"),
        str_c(c(980, 850, 740, 640, 550, 480, 410, 360, 310, 270, 230, 200, 170, 150, 
                130, 110, 96, 83, 72, 62, 54, 46, 40, 35, 30, 26, 22, 19), " kDa"))

#x1 <- colnames(Protein_com)[q]
x1 <- factor(x1, levels = unique(x1))
x2 <- as.character(x1)
x2[seq(2, length(x1), 2)] <- ""
x3 <- c(str_c(5.6, " MDa"),  4.9, 4.2, 3.6, 3.2, 2.7, 2.4, 2.0, 1.8, 1.5, 1.3, str_c(1.1, " MDa"),
        str_c(980, " kDa"), 850, 740, 640, 550, 480, 410, 360, 310, 270, 230, 200, 170, 150, 
        130, 110, 96, 83, 72, 62, 54, 46, 40, 35, 30, 26, 22, str_c(19, " kDa"))
Gl <- rep("",6)
Gn <- rep("",6)

########################################################################################################################################################################################
#ui
ui <- navbarPage(
  "PROMIS4Cyanos", id="nav",
  tabPanel("Introduction",
           sidebarLayout( 
             position = "left", 
             sidebarPanel(
               width = "4",
               strong("Abstract", style = "font-family: 'times'; font-size: 32pt"),
               p("Protein-small molecule interactions can play important roles in the regulation of metabolism and development. In cyanobacteria, some transcription
               factors bind small metabolites as co-repressors or inducers, like CmpR that is stimulated through 2-phosphoglycolate and ribulose 1,5-bisphosphate. For
               the repressor NdhR(CcmR), the metabolites 2-oxoglutarate and NADP",tags$sup("+", .noWS = c("before")), "have been confirmed as corepressor molecules, thereby increasing the binding of this
                 repressor to two regions upstream of ndhR and ndhF." , 
                 br(),
                 "2-oxoglutarate is also the signaling molecule for NtcA, a regulator of nitrogen homeostasis in 
                 cyanobacteria, that regulates the transcription of genes related to nitrogen assimilation. NtcA with its promoter element is not sufficient for
                 the activation of transcription and 2-oxoglutarate is required for transcriptional initiation.", br(), 
                 "However, due to the lack of system-wide approaches, only a 
                 minority of those regulatory molecules are known. In the center of", strong("PROMIS"),"(", strong("PRO", .noWS = c("before", "after")), "tein", strong("M", .noWS = c("after")), "etabolite", strong("I", .noWS = c("after")), 
                 "nteractions using", strong("S", .noWS = c("after")),"ize separation) is a biochemical 
                                            method utilizing the big size difference between proteins and small molecules. The hypothesis is that small molecules/metabolites interact with proteins
                                            and form stable complexes which will fractionate together, appearing in the high molecular weight fractions. Our metabolomics based analysis of small 
                                            molecules co-fractionating with proteins identified a multitude of different metabolites in", em("Synechocystis"), "PCC 6803-M, suggesting the existence of small
                                            molecules bound to proteins that represent new potential regulatory molecules. The following proteomics based analysis across protein-containing fractions 
                                            that show similar elution behavior like the analyzed metabolites result in the prediction of new regulatory interaction partners. The method shown here was
                                            established for", em("Arabidopsis thaliana"), "(Veyel, D.", em("et al", .noWS = c("after")),"., 2017 and Veyel, D.", em("et al", .noWS = c("after")),"., 2018) and was adapted to", em("Synechocystis"),
                 "PCC 6803-M cell cultures, but is also applicable to other biological systems.", style = "font-family: 'times'; font-size: 14pt"),
               br(),
               p("If you are using this Shiny App for your own research please cite:", style = "font-family: 'times'; font-size: 16pt"),
               p("add", span(em("Citation"), style = "font-family: 'courier'; color:blue"), style = "font-family: 'times'; font-size: 16pt"),
               p("...and visit our", span(style = "...", htmltools::a("Cyanolab Homepage", href="http://www.cyanolab.de/")), " for the latest update of our research.", style = "font-family: 'times'; font-size: 16pt")
             ),    
             
             mainPanel(
               imageOutput("Image_describe")
             )
             
           )
           
  ),
  tabPanel(
    "PROMIS Heatmap",
    sidebarLayout( 
      position = "left",
      sidebarPanel(
        pickerInput(inputId = "Metabolite_ID", label = "Please choose  Metabolite: ",
                    choices = sort(unique(as.character(Metabolite_com$ID))), 
                    options = list(`actions-box` = TRUE, `live-search` = TRUE), multiple = T),
        pickerInput(inputId = "Protein_Name", label = "Please choose Protein: ",
                    choices = P_list, 
                    options = list(`actions-box` = TRUE, `live-search` = TRUE), multiple = T),
        materialSwitch(inputId = "Peak_auto", label = "Do you want to filter the samples further?", value= FALSE),
        conditionalPanel(condition = "input.Peak_auto",
                         pickerInput(inputId = "Met_Peaks", label = "Metabolite Peaks: ",
                                     choices = 6:45, selected = 6:45, 
                                     options = list(`actions-box` = TRUE),multiple = T),
                         pickerInput(inputId = "Prot_Peaks", label = "Protein Peaks: ",
                                     choices = c(0,6:45), selected = c(0,6:45), 
                                     options = list(`actions-box` = TRUE),multiple = T),
                         pickerInput(inputId = "Prot_Peak_Max", label = "Protein, highest Peak in sample No: ",
                                     choices = c(0,6:45), selected = c(0,6:45), 
                                     options = list(`actions-box` = TRUE),multiple = T),
                         sliderInput(inputId = "Prot_Peak_No", label = "Protein, number of Peaks: ",
                                     min = 0, max= 18, value = c(0, 18))),
        
        materialSwitch(inputId = "size_auto", label = "change Size of plot", value= FALSE),
        conditionalPanel(condition = "input.size_auto",
                         sliderInput(inputId = "height_Met", label = "Please adjust Metabolite-Plot Height: ",
                                     min = 2, max = 40, value = 10,  step = 1),
                         sliderInput(inputId = "height_Prot", label = "Please adjust Protein-Plot Height: ",
                                     min = 2, max = 40, value = 10,  step = 1),
                         sliderInput(inputId = "Plot_width", label = "Please adjust Plot width:",
                                     min = 10, max = 200, value = 50,  step = 2)),
        
        downloadButton("downloadPlot", "Download Graphical Output"),
        selectInput("download_type", "Output Format:", 
                    choices=c("png", "pdf", "eps", "ps", "tex", "jpeg", "tiff", "bmp", "svg", "wmf"),
                    selected = "png", width="40%")
      ), #sidebarPanel
      mainPanel( 
        tabPanel("PROMIS Heatmap", 
                 uiOutput("PROMISHeatmap_summaryUI") 
        ) #tabPanel
      ) #mainPanel
    ) #sidebarLayout
  ),
  tabPanel("Metabolite-binding partners", #tabPanel 3
           sidebarLayout( 
             position = "left",
             sidebarPanel(
               pickerInput(inputId = "Protein_Name2", label = "Please choose Protein: ",
                           choices = P_list, 
                           options = list(`actions-box` = TRUE, `live-search` = TRUE), 
                           multiple = FALSE),
               prettyCheckbox(
                 inputId = "repeats", label = "show standard deviation", 
                 icon = icon("check"), value = TRUE),
               materialSwitch(inputId = "PMI_auto", label = "Automatic Protein peak detection", 
                              value= TRUE),
               conditionalPanel(
                 condition = "!input.PMI_auto",
                 p("Choose peaks:"),
                 #should create explanation page
                 pickerInput(inputId = "No_peaks", label = "Please choose number of Protein-peaks: ",
                             choices = 1:10, multiple = FALSE),
                 uiOutput("whichpeak")),
               downloadButton("downloadPlot_Pro_Meta", "Download"),
               selectInput("download_type_Pro_Meta", "Output Format:", 
                           choices=c("png", "pdf", "eps", "ps", "tex", "jpeg", "tiff", "bmp", "svg", "wmf"),
                           selected = "png", width="40%")
             ), #sidebarPanel
             mainPanel( 
               tabPanel("PROMIS Heatmap", 
                        uiOutput("PROMISHeatmap_summaryUI2") ,
                        uiOutput("Replicates"),
                        uiOutput("Meta_partnersUI")
               ) #tabPanel
             ) #mainPanel
           ) #sidebarLayout
  ),
  tabPanel("Protein-Protein-Interaction", #tabPanel
           sidebarLayout( 
             position = "left",
             sidebarPanel(
               awesomeRadio(inputId = "PPItype",
                            label = "Do you want to search for PPIs or compare manually?", 
                            choices = c("search", "manual comparison"),
                            selected = "search"),
               conditionalPanel(condition = "input.PPItype=='manual comparison'",
                                pickerInput(inputId = "Protein_P_Name", label = "Please choose Proteins: ",
                                            choices = P_list, 
                                            options = list(`actions-box` = TRUE, `live-search` = TRUE), multiple = TRUE)),
               conditionalPanel(condition = "input.PPItype=='search'",
                                pickerInput(inputId = "Protein_P_Name_search", label = "Please choose a Protein: ",
                                            choices = P_list, 
                                            options = list(`actions-box` = TRUE, `live-search` = TRUE), multiple = FALSE)),
               prettyCheckbox(inputId = "PP_repeats", 
                              label = "show standard deviation", icon = icon("check"),
                              value = TRUE),
               
               downloadButton("downloadPlotPPI", "Download"),
               selectInput("download_typePPI", "Output Format:", 
                           choices=c("png", "pdf", "eps", "ps", "tex", "jpeg", "tiff", "bmp", "svg", "wmf"),
                           selected = "png", width="40%")
             ), #sidebarPanel
             mainPanel( 
               tabPanel("PROMIS Heatmap", 
                        conditionalPanel(condition = "input.PPItype=='manual comparison'",
                                         uiOutput("PP_map_UI"),
                                         verbatimTextOutput("PP_map_text")),
                        conditionalPanel(
                          condition = "input.PPItype=='search'",
                          conditionalPanel(condition = "!is.null(input.Protein_P_Name_search)",
                                           plotOutput("PPI_search", height = 400, width = 1000),
                                           verbatimTextOutput("PP_map_search"),
                                           DT::dataTableOutput('PPI_search_results')))
               ) #tabPanel
             ) #mainPanel
           ) #sidebarLayout
  )#tabPanel
)


########################################################################################################################################################################################
#server
server <- function(input, output, session){
  #panel 1:
  output$Image_describe <- renderImage({
    filename <- 'Workflowpic.png'
    
    list(src = filename, alt = "Alternate text")
  }, deleteFile = FALSE)
  
  ####################################################################
  #panel 2:
  HeatmapHeight <- reactive({ req(input$height_Met)
    (as.numeric(input$height_Met)+ as.numeric(input$height_Prot))*20})
  HeatmapHeight_M <- reactive({ req(input$height_Met)
    as.numeric(input$height_Met)*20})
  HeatmapHeight_P <- reactive({ req(input$height_Prot)
    as.numeric(input$height_Prot)*20})
  HeatmapWidth <- reactive({ req(input$Plot_width)
    as.numeric(input$Plot_width)*20})
  
  
  PROMIS_Met <- reactive({
    Gene_ID_in <- input$Metabolite_ID
    Peak_in <- input$Met_Peaks
    
    data <- Metabolite_com %>% filter( ID %in% Gene_ID_in) 
    
    if(input$Peak_auto){
      #which Metabolites have Peaks in the estimated area?
      a<- as.integer(which(sapply(data$Peaks, function(i)
        any(str_split(i, ", ")[[1]] %in% Peak_in))))
      data <- data[a,]
    }
    
    data <- data[!duplicated(data$ID),1:which(colnames(data)=="F45")]
    data <-  reshape2::melt(data, id.vars=c("ID", "Name",  "Feature", "Max", "Peaks", "No_of_peaks"))
    data <- data[which(data$variable!="X"), ]
    data_dedup <- data[!duplicated(data$Name),]
    
    
    #gradient, 0 to 1e-99 #blue; 1e-99 to 0.2 #gradient; 0.2 to 1.0 #violet
    ggplot(data, aes(x = variable, y = Name, fill = as.numeric(value)) ) + 
      geom_tile() +
      scale_fill_gradientn(limits = c(0,1), "abundance", 
                           colours = c("white", "red", "darkviolet")
                           , values = c(0,0.25,1)) +
      scale_y_discrete(name = "Metabolites",
                       limits=data_dedup$Name[ order( -as.numeric(data_dedup$Max)) ] ) +
      scale_x_discrete(name = "Fractions") +
      theme_bw() + 
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
            panel.spacing.y = unit(-0.1, "lines"), legend.background = element_rect(linetype = 2, linewidth = 0.5, colour = 1),
            legend.position = "none", axis.title.x=element_blank(), axis.text.x=element_blank(),
            axis.ticks.x=element_blank(), axis.title.y = element_blank(),
            axis.text.y = element_text(size = 12, face = "plain")) 
  })
  
  
  PROMIS_Prot <- reactive({
    Gene_ID_in <- unique(Protein_com$ID[which(Protein_com$Name_dect %in% input$Protein_Name )])
    Peak_in <- input$Prot_Peaks
    Peak_no_in <- input$Prot_Peak_No
    Peak_max_in <- input$Prot_Peak_Max
    
    data <- Protein_com %>% filter( 
      ID %in% Gene_ID_in,
      No_of_peaks %in% c(Peak_no_in[1]:Peak_no_in[2]),
      (Max %in% Peak_max_in |
         Max_2 %in% Peak_max_in ))
    
    a<- as.integer(which(sapply(data$Peaks, function(i)
      any(str_split(i, ", ")[[1]] %in% Peak_in))))
    data <- data[a,]
    data <- data[!duplicated(data$ID),]
    
    data <- data[,c(1:which(colnames(data)=="F45"), which(colnames(data)=="Mw_pos"))]
    data <-  reshape2::melt(data, id.vars=c("ID", "Name",  "Feature", "Max", "Peaks", "No_of_peaks", "Mw_pos"))
    data_dedup <- data[!duplicated(data$ID),]
    data$lab <- ""
    
    
    for(i in unique(data$ID)){
      b <- which(data$ID==i)
      if(any(data$Mw_pos[b]<40.5)){
        b1 <- which(str_c("F", round(data$Mw_pos[b][1],0)+5)==data$variable & data$ID==i)
        data$lab[b1] <- "*"
      }
    }  
    
    ggplot(data, aes(x = variable, y = ID, fill = as.numeric(value)) ) + 
      geom_tile() +
      scale_fill_gradientn(limits = c(0,1), "abundance", 
                           colours = c("white", "red", "darkviolet")
                           , values = c(0,0.25,1)) +
      scale_y_discrete(name = "Proteins",
                       limits=data_dedup$ID[ order( -as.numeric(data_dedup$Max)) ] ) +
      scale_x_discrete(name = "Fractions") +
      theme_bw() + labs(alpha = "Rel. Abundance") + #+ guides(alpha = guide_legend(label.position = "bottom"), fill = guide_legend(label.position = "right")) +
      theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),panel.spacing.y = unit(-0.1, "lines"), #legend.position = c(0.8,0.8),
            #legend.background = element_rect(linetype = 2, size = 0.5, colour = 1),
            legend.position = "bottom",
            axis.title.y = element_blank(),
            axis.text.y = element_text(size = 12, face = "plain"),
            plot.margin = margin(t = 0, r = 0, b = 0, l = 60)) + #+ eval(call)
      geom_text(aes(label = lab), color = "black", size = 10) 
  })
  
  HeatMapPlot <- reactive({
    egg::ggarrange(PROMIS_Met(), PROMIS_Prot(), 
              ncol = 1, nrow = 2, heights = c(HeatmapHeight_M(), HeatmapHeight_P()),
              labels = c("Metabolites", "Proteins"))
  })
  
  output$downloadPlot <- downloadHandler(
    filename = function() {
      paste("PROMIS4Cyanos_HeatMap.", input$download_type, sep="")
    },
    content = function(file) {
      if(input$download_type=="svg"){
        save_plot(file, plot = HeatMapPlot(), base_width = HeatmapWidth()/50, base_height = HeatmapHeight()/50, units = "in", 
                  device = input$download_type, fix_text_size = FALSE)
      }else{
        save_plot(file, plot = HeatMapPlot(), base_width = HeatmapWidth()/50, base_height = HeatmapHeight()/50, units = "in", 
                  device = input$download_type)
      }},
    contentType = input$download_type
  )
  
  output$PROMISHeatmap_summary <- renderPlot(HeatMapPlot())
  
  output$PROMISHeatmap_summaryUI <- renderUI({
    if(is.null(input$Metabolite_ID) | is.null(input$Protein_Name)){
      p("Please select at least one Metabolites and one Gene",  style = "font-family: 'times'; font-size: 16pt")
    }else{
      plotOutput("PROMISHeatmap_summary", height = HeatmapHeight(), width = HeatmapWidth())
    }
  })
  
  ####################################################################
  #panel 3:
  i_Pro <- reactive({which(Protein_com$Name_dect==input$Protein_Name2)})
  
  P1 <- reactive({
    i_Pro <- i_Pro()
    if(input$PMI_auto){
      Pk <- separate_Peaks(line = as.numeric(Protein_com[i_Pro,q]), 
                           Peaks = as.integer(unlist(str_extract_all(Protein_com$Peaks[i_Pro],
                                                                     one_or_more(DGT))))-5)
      
    }else{
      Pk <- matrix(0, nrow = as.numeric(input$No_peaks), ncol = length(q))
      for(i in 1:as.numeric(input$No_peaks)){
        L <- list(input$NPeak_1, input$NPeak_2, input$NPeak_3, input$NPeak_4, input$NPeak_5, 
                  input$NPeak_6, input$NPeak_7, input$NPeak_8, input$NPeak_9, input$NPeak_10)[[i]]
        a <- which(x1==L[1]):which(x1==L[2])
        Pk[i,a] <-  as.numeric(Protein_com[i_Pro,q[a]])
      }}
    Pk
  })
  
  name <- reactive({
    if(!is.null(P1())){
      if(input$PMI_auto){
        sapply(1:nrow(P1()), function(i)
          str_c("Peak ",x1[which(P1()[i,]==max(P1()[i,]))[1]]))
      }else{ 
        str_c("Peak_",1:as.numeric(input$No_peaks))
      }
    }else{NULL}
  })
  
  P3 <- reactive({
    if(!is.null(P1())){
      ma <- sapply(1:nrow(P1()), function(i)
        max(P1()[i,]))
      P1()/ma
    }else{NULL}
  })
  
  Protein_peak_picture <- reactive ({
    i_Pro <- i_Pro()
    P0 <- data.frame(Name = Protein_com$ID[i_Pro], x = x1, y = as.numeric(Protein_com[i_Pro,q]))
    
    if(!is.null(P1())){
      P1 <-P1()
      name <- name()
      
      for(i in 1:nrow(P1)){
        P0 <- rbind(P0, data.frame(Name = name[i], x = x1, y = as.numeric(P1[i,])))
      }
      P0$Name <- factor(P0$Name, levels = unique(P0$Name))
    }
    i_P2 <- which(Data$ID == Protein_com$ID[i_Pro])
    P0$y_lo <- P0$y
    P0$y_hi <- P0$y
    P0$y_lo[1:40] <- as.numeric(Data[i_P2, which(str_detect(colnames(Data), "sd_min_"))])
    P0$y_hi[1:40] <- as.numeric(Data[i_P2, which(str_detect(colnames(Data), "sd_max_"))])
    
    separate_Picture(P0, show_sd = input$repeats, mono = Protein_com$Mw_pos[i_Pro])
  })
  
  
  output$PROMISHeatmap_summary2 <- renderPlot({ 
    Protein_peak_picture()
  })
  
  #könnte auch einfach ein hochladbares File sein
  Meta <- reactive({
    Meta0 <- Metabolite_com[0,]
    
    for(i in 1:nrow(Metabolite_com)){
      if(Metabolite_com$Peaks[i]!="0"){
        Peaks <- as.integer(unlist(str_extract_all(Metabolite_com$Peaks[i], one_or_more(DGT))))-5
        
        K <- separate_Peaks(line = as.numeric(Metabolite_com[i,q]),
                            Peaks = Peaks)
        
        if(!is.null(K)){
          l1 <- 1+nrow(Meta0)
          l2 <- l1+nrow(K)-1
          Meta0[l1:l2,] <- Metabolite_com[i,]
          Meta0[l1:l2,q] <- K
        }
      }
    }
    Meta0$max_intense <- sapply(1:nrow(Meta0), function(i) max(Meta0[i,q]))
    g <- sapply(1:nrow(Meta0), function(i) x1[which(Meta0[i,q]==Meta0$max_intense[i])][1])
    
    Meta0$Peak_ID <- str_c(Meta0$Meta_molecules, "_",g)
    Meta0[,q] <-  Meta0[,q]/Meta0$max_intense
    Meta0
  })
  
  Meta_binder <- reactive({
    if(!is.null(P1())){
      Meta <- Meta()
      P1 <- P3()
      Pro <- matrix(NA, nrow = length(name()), ncol = nrow(Meta))
      rownames(Pro)<- name()
      colnames(Pro)<- Meta$Peak_ID
      
      pq <- list()
      
      for(i in 1:nrow(Pro)){
        Pro[i, ] <- sapply(1:nrow(Meta), function(i2)
          cor(as.numeric(P1[i,]), as.numeric(Meta[i2,q])))
      }}
    Pr <- data.frame(Name = colnames(Pro), max = sapply(1:ncol(Pro), function(i) max(Pro[,i])))
    Pr[order(Pr$max, decreasing = TRUE),]
  })
  
  Peak_comparison <- reactive({
    
    Meta <- Meta()
    P1 <- P3()
    Pro <- matrix(NA, nrow = length(name()), ncol = nrow(Meta))
    rownames(Pro)<- name()
    colnames(Pro)<- Meta$Peak_ID
    
    pq <- list()
    
    for(i in 1:nrow(Pro)){
      Pro[i, ] <- sapply(1:nrow(Meta), function(i2)
        cor(as.numeric(P1[i,]), as.numeric(Meta[i2,q])))
    }
    
    if(input$PMI_auto){
      na <-  str_sub(name(),6,-1)
    }else{na <- name()}
    
    for(i in 1:nrow(Pro)){
      N <- data.frame(Name =colnames(Pro), co =Pro[i, ])
      N <- N %>% arrange(desc(co))
      N <- transform(N, co_r = round(co,2))
      n <- which(N$co[1:5]>=0.7)
      
      B <- data.frame(Name = name()[i], y = as.numeric(P1[i,]), x = x1)
      for(i2 in n){
        a <- which(Meta$Peak_ID==N$Name[i2])
        B <- rbind(B, data.frame(Name = N$Name[i2], 
                                 y = as.numeric(Meta[a,q]), x = x1))
      }
      B$Name <- factor(B$Name, levels = rev(unique(B$Name)))#
      col <- c("#6A3D9A", "#758fc9", "#33A02C", "#E31A1C", "#FF7F00", "#FB9A99", "#FDBF6F")[1:length(n)]
      B$alpha <- 1
      B$alpha[B$Name==name()[i]] <- 2
      
      p2 <- ggplot(B, aes(x=x, y=y, group=Name, color=Name, alpha = alpha)) + 
        geom_line(linewidth = 2)+
        scale_color_manual(values = c("#0d0d0d", col), 
                           breaks= as.character(unique(B$Name)))+
        ggtitle(na[i]) +
        xlab("Fraction") + ylab("Rel. intensity") +
        scale_alpha(range = c(0.7, 1)) +
        theme_bw()+
        theme(axis.text.x = element_text(angle = 45, hjust=1, size = 11),
              axis.text.y = element_text(size = 12),
              plot.title = element_text(face = "bold.italic", size = 16),
              legend.title = element_blank(),
              legend.text = element_text(size=11))+ 
        guides(alpha = "none", 
               color = guide_legend(override.aes = list(linewidth = 3))) 
      
      xm <- which(B$y==1) %% length(x1)
      xm[xm==0] <- length(x1) 
      
      le <- ifelse(max(xm)< (length(x1)-10),  0, 1)
      xm <- ifelse(max(xm)< (length(x1)-10),  max(xm)+3, min(xm)-11)
      
      for(i2 in n){
        p2 <- p2 + annotate("text", x =xm, y = 1-(i2*0.1), 
                            label = str_c("Pearson: ", N$co_r[i2], 2),
                            hjust = 0, color = col[i2], fontface =2, size = 5)
      }
      pq[[i]] <- p2
    }
    egg::ggarrange(plots = pq, ncol = 1, nrow = length(pq))
    
  })
  
  
  output$Meta_partners  <- renderPlot({ 
    if(!is.null(P1())){
      Peak_comparison()
    }else{p("no significant peaks")}
  })
  
  output$Meta_partnersUI <- renderUI({
    if(is.null(input$Protein_Name2)){
      p("")
    }else if(!is.null(P1())){
      plotOutput("Meta_partners", height = 250*nrow(P1()), width = 1000)
    }else if(is.null(P1())){
      p("no significant peaks")
    }
  })
  
  output$PROMISHeatmap_summaryUI2 <- renderUI({
    if(is.null(input$Protein_Name2)){
      p("Please select at a Gene",  style = "font-family: 'times'; font-size: 16pt")
    }else{
      plotOutput("PROMISHeatmap_summary2", height = 400, width = 1000)
    }
  })
  
  output$Replicates <- renderUI({
    g <- Protein_com$no_of_Rep[i_Pro()]
    M <- Meta_binder()
    Meta <- Meta()
    m <- which(M$max>0.7)
    if(length(m)>0){
      m <- as.integer(sapply(M$Name[m][1:5], function(i) which(Meta$Peak_ID==i)))
      m <- m[!is.na(m)]
      
      Gn <- unique(as.character(unlist(str_split(Meta$Meta_molecules[m], "; "))))
      Gl <- unique(as.character(unlist(str_split(Meta$Meta_link[m], "; "))))
    }
    if(length(Gl)<6){
      Gn[(length(Gn)+1):6]<-""
      Gl[(length(Gl)+1):6]<-""
    }
    
    p(
      ifelse(g==3,"", 
             ifelse(g==2,"*only two replicates available",
                    ifelse(g==1,"*only one replicate available",
                           "*no data availible"))),
      "\n",
      if(Protein_com$link_active[i_Pro()]){
        tags$div(
          "For more information:",
          tags$a(href=Protein_com$link[i_Pro()], 
                 Protein_com$ID[i_Pro()]))
      }else{
        str_c("no link available for ", Protein_com$ID[i_Pro()])
      }, 
      "\n",
      "Potential Binding partners: ",
      tags$br(),tags$a(href=Gl[1], Gn[1]), tags$br(),tags$a(href=Gl[2], Gn[2]),
      tags$br(),tags$a(href=Gl[3], Gn[3]), tags$br(),tags$a(href=Gl[4], Gn[4]),
      tags$br(),tags$a(href=Gl[5], Gn[5]), tags$br(),""
    )
  })
  
  output$whichpeak <- renderUI({
    tagList(
      lapply(1:input$No_peaks, function(i) {
        sliderTextInput(inputId = str_c("NPeak_",i), label = str_c("Peak Area ",i, ": "),
                        choices =  x1, selected = c(x1[1], x1[length(x1)]))
      }))
  })
  
  
  output$downloadPlot_Pro_Meta <- downloadHandler(
    filename = function() {
      paste("PROMIS4Cyanos_Protein_Metabolite.", input$download_type_Pro_Meta, sep="")
    },
    content = function(file) {
      plot_obj <- combined_plot <- ggarrange(Protein_peak_picture(), as_ggplot(Peak_comparison()), ncol = 1, heights = c(1, 0.6*length(name())))
      if(input$download_type_Pro_Meta=="svg"){
        save_plot(file, plot =  plot_obj, base_width = 15, base_height = 5+3*length(name()), units = "in", 
                  device = svglite, fix_text_size = FALSE, bg = "white")
      }else{
        save_plot(file, plot =  plot_obj, base_width = 15, base_height = 5+3*length(name()), units = "in", 
                  device = input$download_type_Pro_Meta, bg = "white")
      }},
    contentType = input$download_type_Pro_Meta
  )
  
  ############################################################################################################################
  #panel 4:
  PPI_manuel <- reactive({
    Gene_IDs <- unique(Protein_com$ID[which(Protein_com$Name_dect %in% input$Protein_P_Name)])
    
    data <- Protein_com %>% filter( ID %in% Gene_IDs) 
    d2 <- Data %>% filter( ID %in% Gene_IDs) 
    data <- data[!duplicated(data$ID),c(1,q)]
    
    D <-data.frame(ID = data$ID[1], x=x1, y = as.numeric(data[1,2:41]), 
                   y_lo = as.numeric(d2[1, which(str_detect(colnames(d2), "sd_min_"))]),
                   y_hi = as.numeric(d2[1, which(str_detect(colnames(d2), "sd_max_"))]))
    
    if(nrow(data)>1){
      for(i in 2:nrow(data)){
        D <- rbind(D, data.frame(ID = data$ID[i], x=x1, y = as.numeric(data[i,2:41]),
                                 y_lo = as.numeric(d2[i, which(str_detect(colnames(d2), "sd_min_"))]),
                                 y_hi = as.numeric(d2[i, which(str_detect(colnames(d2), "sd_max_"))])))
      }}
    elution_graph(D, sd = input$PP_repeats)
  })
  
  output$PPI <- renderPlot({
    PPI_manuel()
  })
  
  GID <- reactive({
    unique(Protein_com$ID[which(Protein_com$Gen_name_com == input$Protein_P_Name_search)])
  })
  
  DR <-  reactive({
    Gene_IDs <- GID()
    PP2 <- PP[which(PP$P1 == Gene_IDs | PP$P2 == Gene_IDs),]
    PP2 <- PP2 %>% mutate(bind = c(P1, P2)[which(c(P1, P2) != Gene_IDs)])
    
    Da <- data.frame(Name = sapply(PP2$bind, function(i) 
      Protein_com$Name[which(Protein_com$ID==i)][1]),
      alternative.Name = sapply(PP2$bind, function(i) 
        Protein_com$Gen_name[which(Protein_com$ID==i)][1]),
      pearson = PP2$PCCm,
      STRING_score = PP2$STRING_Score)
    
    Da <- Da[order(Da$pearson, decreasing = TRUE),]
    Da$pearson <- round(Da$pearson, 2)
    Da
  })
  
  
  PPI_auto <- reactive({
    Gene_IDs <- GID()
    Da <- DR()
    
    Gi <- rownames(Da)[input$PPI_search_results_rows_selected]
    m <- as.integer(sapply(c(Gene_IDs, Gi), function(i) which(Protein_com$ID==i)[1]))
    
    data <- Protein_com[m, ]
    d2 <- Data[m, ]
    data <- data[!duplicated(data$ID),c(1,q)]
    
    D <-data.frame(ID = data$ID[1], x=x1, y = as.numeric(data[1,2:41]), 
                   y_lo = as.numeric(d2[1, which(str_detect(colnames(d2), "sd_min_"))]),
                   y_hi = as.numeric(d2[1, which(str_detect(colnames(d2), "sd_max_"))]))
    
    if(nrow(data)>1){
      for(i in 2:nrow(data)){
        D <- rbind(D, data.frame(ID = data$ID[i], x=x1, y = as.numeric(data[i,2:41]),
                                 y_lo = as.numeric(d2[i, which(str_detect(colnames(d2), "sd_min_"))]),
                                 y_hi = as.numeric(d2[i, which(str_detect(colnames(d2), "sd_max_"))])))
      }
    }
    D$ID <- factor(D$ID, levels = rev(unique(D$ID)))#
    
    l <- nrow(data)-1
    if(l==0){
      col1 <- "#0d0d0d"
    }else{
      col1 <- c(c(brewer.pal(max(l, 3),"Set2"),brewer.pal(max(l, 3),"Set1"))[1:l], "#0d0d0d")
    }
    
    elution_graph(D, sd = input$PP_repeats, col = col1)
  })
  
  output$PPI_search <- renderPlot({
    PPI_auto()
  })
  
  output$PPI_search_results <- DT::renderDataTable({DR()})
  
  output$PP_map_UI <- renderUI({
    if(is.null(input$Protein_P_Name)){
      p("")
    }else{
      plotOutput("PPI", height = 400, width = 1000)
    }
  })
  
  
  PPI_real <- reactive({
    if(input$PPItype=='manual comparison'){
      PPI_manuel()
    }else{
      PPI_auto()
    }
  })
  
  output$downloadPlotPPI <- downloadHandler(
    filename = function() {
      paste("PROMIS4Cyanos_PPI.", input$download_typePPI, sep="")
    },
    content = function(file) {
      if(input$download_typePPI=="svg"){
        save_plot(file, plot = PPI_real(), base_width = 25, base_height = 10, units = "in", 
                  device = input$download_typePPI, fix_text_size = FALSE)
      }else{
        save_plot(file, plot = PPI_real(), base_width = 25, base_height = 10, units = "in", 
                  device = input$download_typePPI)
      }},
    contentType = input$download_typePPI
  )
  
  
  output$PP_map_text <- renderText({
    PID <- which(Protein_com$Name_dect %in% input$Protein_P_Name)
    PID <- PID[order(str_extract(Protein_com$ID[PID], repeated(DGT,4,4)))]
    str_c(Protein_com$ID[PID], ": " ,round(Protein_com$Mw[PID],2), " kDa", collapse = "\n")
  })  
  
  output$PP_map_search <- renderText({
    Gene_IDs <- GID()
    Da <- DR()
    Gi <- rownames(Da)[input$PPI_search_results_rows_selected]
    PID <- as.integer(sapply(c(Gene_IDs, Gi), function(i) which(Protein_com$ID==i)[1]))
    PID <- PID[order(str_extract(Protein_com$ID[PID], repeated(DGT,4,4)))]
    str_c(Protein_com$ID[PID], ": " ,round(Protein_com$Mw[PID],2), " kDa", collapse = "\n")
  })
}

shinyApp(ui = ui, server=server) 























