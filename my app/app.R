library(shiny)
library(ggplot2)

gene_long=read.csv("data/gene_level_long.csv", stringsAsFactors= FALSE )
sgrna_long=read.csv("data/sgrna_level_long.csv", stringsAsFactors= FALSE)

drop_nt =function(d) d[!grepl("^NonTargetingControl", d$gene), ,drop=FALSE]
keep_lfc=function(d) d[!is.na(d$lfc), , drop=FALSE]

gene_long=keep_lfc(drop_nt(gene_long))
sgrna_long=keep_lfc(drop_nt(sgrna_long))

CONTRASTS =sort(unique(gene_long$contrast))
GENES =sort(unique(gene_long$gene))


plot_genes_bars =function(d){
  d$gene =factor(d$gene, levels =d$gene[order(d$lfc)])
  ggplot(d, aes(gene, lfc, fill =lfc >0))+
    geom_col(width =  0.75)+
    geom_hline(yintercept = 0, colour ="gray30")+
    scale_fill_manual(values = c('TRUE' ="red", 'FALSE'= "black"), guide ="none")+
    coord_flip()+
    labs(x = NULL, y= "Log2 Fold Change",
         subtitle = "red =enriched, black =depleted")+
    theme_bw(base_size = 12)
}

plot_sgrna_box =function(d, points =FALSE){
  ord= tapply(d$lfc, d$gene, median, na.rm=TRUE)
  d$gene=factor(d$gene, levels =names(sort(ord)))
  p=ggplot(d, aes(gene, lfc))+
    geom_hline(yintercept = 0, linetype ="dashed", colour="grey40")+
    geom_boxplot(fill="grey85", outlier.size = 0.6)+
    coord_flip()+
    labs(x =NULL, y= "Log2 Fold Change per guide",
         subtitle = "spread shows whether guides agree") +
    theme_bw(base_size = 12)
  if (isTRUE(points)) p=p+geom_jitter(height = 0.15, size =0.7, alpha =0.5)
  p
}
  
ui = fluidPage(
  titlePanel(" GSE302623: in vivo CRISPR screen in mouse KPC tumors"),
  sidebarLayout(
    sidebarPanel(
      width= 3,
      radioButtons("level", "view",
                   c("Gene level (bar)" ="gene",
                     "sgrna level (box)" = "sgrna"),
                   selected =" gene"),
      selectInput("contrast", "Contrast",  choice =CONTRASTS,
                  selected = CONTRASTS[1]),
      helpText("The two contrasts are reciprocal comparision of the same",
               "tumors, so signs mirror between them."),
      hr(),
      selectizeInput("genes", "Genes (optional)", choices =NULL,
                     multiple =TRUE,
                     options = list(placeholder ="strongest genes",
                                    plugins=list("remove_button"))),
      sliderInput("topn","How many genes when non selected",
                  min=5, max=20, value =15, step=5),
      conditionalPanel("input.level =='sgrna'",
                       checkboxInput("points", "Overlay guide points", FALSE)),
      downloadButton("download", "Download shown rwas (CSV)", class ="btn-sm")
    ), 
    mainPanel(
      width= 9,
      plotOutput("plot", height ="520px"),
      tableOutput("table")
      
        )
      )
    )


###server

server = function(input, output, session){
  updateSelectInput(session, "genes", choices =GENES)
  
  # WHICH genes to show: the chosen ones, else the strongest at gene level.
  focus_genes =reactive({
    if (length(input$genes)) return(input$genes)
    d =gene_long[gene_long$contrast ==input$contrast, ]
    strength = tapply(abs(d$lfc), d$gene,max, na.rm=TRUE)
    names(sort(strength, decreasing = TRUE))[seq_len(min(input$topn, length(strength)))]
  })
  
  #One filter, feeding the plot, the table and the downlaod.
  
  shown_rows =reactive({
    d=if(identical(input$level,"sgrna")) sgrna_long else gene_long
    d=d[d$contrast == input$contrast & d$gene %in% focus_genes(), , drop =FALSE]
    validate(need(nrow(d) >0, "No rows for this selection."))
    d
  })
  
  output$plot =renderPlot({
    d=shown_rows()
    if (identical(input$level, "gene")) plot_genes_bars(d)
    else plot_sgrna_box(d, isTRUE(input$points))
    
  })
  
  output$table =renderTable({
    d=shown_rows()
    head(d[order(d$fdr, -abs(d$lfc)), ], 200)
    }, digits =4, rownames=FALSE, striped = TRUE)
  output$download =downloadHandler(
    filename = function() paste0("GSE302623_", input$level, "_", input$contrast, ".csv"),
    content = function(file) write.csv(shown_rows(), file, row.names = FALSE)
  )
}

shinyApp(ui, server)


