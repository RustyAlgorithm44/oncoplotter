# ==========================================================
# Oncoprint Plot Generator - Shiny App
# Author: Guruguhan (adapted for deployment)
# ==========================================================

library(shiny)
library(colourpicker)
library(dplyr)
library(tidyr)
library(readr)

# ---------------- UI ----------------
ui <- fluidPage(
  tags$head(
    tags$link(rel = "stylesheet", href = "style.css")
  ),
  
  titlePanel("Oncoprint Plot Generator"),
  
  sidebarLayout(
    sidebarPanel(
      fileInput("datafile", "Upload CSV File", accept = ".csv"),
      numericInput("width", "Plot Width (inches)", 13, min = 3, step = 0.5),
      numericInput("height", "Plot Height (inches)", 5, min = 2, step = 0.5),
      uiOutput("colorSelectors"),
      actionButton("generate", "Generate Plots", class = "btn-primary"),
      hr(),
      downloadButton("download_pct", "Download % Plot"),
      downloadButton("download_num", "Download Count Plot")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Percent Altered Plot", plotOutput("oncoplot_pct", height = "auto")),
        tabPanel("Count Plot", plotOutput("oncoplot_num", height = "auto")),
        tabPanel("Help", 
                 h4("Instructions:"),
                 tags$ul(
                   tags$li("Upload a CSV with columns: MRN, Gene, and Mutation status"),
                   tags$li("Choose colors for each variant type"),
                   tags$li("Adjust plot size if needed"),
                   tags$li("Click 'Generate Plots' to render and download")
                 ))
      )
    )
  )
)

# ---------------- SERVER ----------------
server <- function(input, output, session) {
  
  # Reactive: read uploaded data
  df <- reactive({
    req(input$datafile)
    read_csv(input$datafile$datapath, show_col_types = FALSE)
  })
  
  # Reactive: extract variant types
  variants <- reactive({
    req(df())
    unique(na.omit(df()$`Mutation status`))
  })
  
  # Dynamic color selectors
  output$colorSelectors <- renderUI({
    req(variants())
    lapply(variants(), function(v) {
      colourInput(inputId = paste0("col_", v),
                  label = paste("Color for", v),
                  value = sprintf("#%06X", sample(0:0xFFFFFF, 1)))
    })
  })
  
  # Reactive: collect colors into named vector
  userColors <- reactive({
    req(variants())
    cols <- sapply(variants(), function(v) input[[paste0("col_", v)]])
    names(cols) <- variants()
    cols
  })
  
  # --- Core processing and plotting functions ---
  generate_matrix <- function(df) {
    df <- df %>%
      separate_rows(Gene, `Mutation status`, sep = ";\\s*") %>%
      mutate(`Mutation status` = ifelse(`Mutation status` == "VUS", "Negative", `Mutation status`))
    
    genes <- unique(na.omit(df$Gene))
    patients <- unique(df$MRN)
    
    mat <- matrix(NA, nrow = length(genes), ncol = length(patients),
                  dimnames = list(genes, patients))
    
    for (i in seq_len(nrow(df))) {
      g <- df$Gene[i]
      p <- df$MRN[i]
      s <- df$`Mutation status`[i]
      if (!is.na(g) && !is.na(s) && s != "") {
        mat[g, p] <- s
      }
    }
    
    patients_with_mut <- colSums(!is.na(mat) & mat != "Negative") > 0
    mat <- mat[, c(which(patients_with_mut), which(!patients_with_mut)), drop = FALSE]
    mat
  }
  
  plot_oncoprint <- function(mat, values, alt_colors, label_fmt) {
    nrow <- nrow(mat)
    ncol <- ncol(mat)
    op <- par(mar = c(0.2, 3.5, 0.2, 7))
    plot(NA, NA, xlim = c(0.5, ncol + 15), ylim = c(0.5, nrow + 0.5),
         xaxt = 'n', yaxt = 'n', xlab = '', ylab = '', bty = 'n')
    axis(2, at = 1:nrow, labels = rownames(mat), las = 2, line = -2.5, tick = FALSE, cex.axis = 0.8)
    for (i in 1:nrow) for (j in 1:ncol)
      rect(j - 0.4, i - 0.4, j + 0.4, i + 0.4, col = "grey95", border = "grey90")
    for (i in 1:nrow) {
      for (j in 1:ncol) {
        s <- mat[i, j]
        if (!is.na(s) && s != "Negative") {
          col <- alt_colors[s]
          if (is.na(col)) col <- "grey50"
          rect(j - 0.4, i - 0.4, j + 0.4, i + 0.4, col = col, border = 'grey30')
        }
      }
      text(ncol + 2, i, sprintf(label_fmt, values[i]), col = 'blue', adj = 0, cex = 0.9)
    }
    par(xpd = TRUE)
    legend(ncol + 10, nrow + 0.5, legend = names(alt_colors), fill = alt_colors,
           cex = 0.8, bty = 'n', y.intersp = 1.1, xjust = 0)
    par(xpd = FALSE)
  }
  
  # ---- PLOT RENDERING ----
  observeEvent(input$generate, {
    req(df(), userColors())
    
    mat <- generate_matrix(df())
    pct <- rowSums(!is.na(mat) & mat != "Negative") / ncol(mat) * 100
    counts <- rowSums(!is.na(mat) & mat != "Negative")
    o <- order(pct, decreasing = FALSE)
    mat <- mat[o, , drop = FALSE]
    pct <- pct[o]
    counts <- counts[o]
    
    output$oncoplot_pct <- renderPlot({
      plot_oncoprint(mat, pct, userColors(), "%.1f%%")
    }, height = function() { input$height * 80 })
    
    output$oncoplot_num <- renderPlot({
      plot_oncoprint(mat, counts, userColors(), "%d")
    }, height = function() { input$height * 80 })
  })
  
  # ---- DOWNLOAD HANDLERS ----
  output$download_pct <- downloadHandler(
    filename = function() paste0("oncoplot_percent.png"),
    content = function(file) {
      req(df(), userColors())
      mat <- generate_matrix(df())
      pct <- rowSums(!is.na(mat) & mat != "Negative") / ncol(mat) * 100
      o <- order(pct, decreasing = FALSE)
      mat <- mat[o, , drop = FALSE]
      pct <- pct[o]
      png(file, width = input$width, height = input$height, units = "in", res = 300)
      plot_oncoprint(mat, pct, userColors(), "%.1f%%")
      dev.off()
    }
  )
  
  output$download_num <- downloadHandler(
    filename = function() paste0("oncoplot_counts.png"),
    content = function(file) {
      req(df(), userColors())
      mat <- generate_matrix(df())
      counts <- rowSums(!is.na(mat) & mat != "Negative")
      o <- order(counts, decreasing = FALSE)
      mat <- mat[o, , drop = FALSE]
      counts <- counts[o]
      png(file, width = input$width, height = input$height, units = "in", res = 300)
      plot_oncoprint(mat, counts, userColors(), "%d")
      dev.off()
    }
  )
}

# ---------------- RUN ----------------
shinyApp(ui, server)