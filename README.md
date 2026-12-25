
# Shinyapp-explorer

Interactive Shiny app for exploring gene- and sgRNA-level results from the GSE302623 in vivo CRISPR screen in mouse KPC tumors.

## Open the app

[Launch the deployed Shiny app](https://t2hxvm-shirali-obul.shinyapps.io/my_app/).

## Run locally

1. Install R and the required packages:

   ```r
   install.packages(c("shiny", "ggplot2"))
2. To deploy run in R
rsconnect::deployApp("my app")
