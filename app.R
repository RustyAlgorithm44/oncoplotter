# ==========================================================
# Oncoprint Plot Generator - Shiny App (Enhanced Version)
# ==========================================================

library(shiny)
library(colourpicker)
library(dplyr)
library(tidyr)
library(readr)
library(bslib)

# ---------------- UI ----------------
ui <- fluidPage(
  # theme = bs_theme(bootswatch = "flatly"),  # Removed theme setting for simplicity (uses default fluidPage)
  
  titlePanel("🧬 Oncoprint Plot Generator"),
  
  sidebarLayout(
    sidebarPanel(
      fileInput("datafile", "Upload CSV File", accept = ".csv"),
      actionButton("load_example", "Load Example File", icon = icon("file-upload")),
      tags$div(style = "margin-top: 8px;"),
      tags$small("Upload a CSV with columns: MRN, Gene, Mutation status"),
      tags$hr(),
      
      textAreaInput("paste_data", "Or paste your data (CSV format):", 
                    rows = 5, 
                    placeholder = "Paste CSV data here...\nMRN,Gene,Mutation status\n001,TP53,Missense\n002,KRAS,Gain\n001,EGFR,Missense"),
      hr(),
      
      numericInput("width", "Plot Width (inches)", 13, min = 3, step = 0.5),
      numericInput("height", "Plot Height (inches)", 5, min = 2, step = 0.5),

      # VUS handling option
      radioButtons("vus_option", "How should VUS be handled?",
                   choices = c("Plot as separate variant" = "plot",
                               "Treat as Negative" = "negative"),
                   selected = "negative"),
      
      uiOutput("colorSelectors"),
      actionButton("generate", "Generate Plots", class = "btn-primary"),
      hr(),
      downloadButton("download_pct", "Download % Plot"),
      downloadButton("download_num", "Download Count Plot")
      # hr(),
      # Removed: checkboxInput("darkmode", "🌙 Dark mode", FALSE)
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Percent Altered Plot", plotOutput("oncoplot_pct", height = "auto")),
        tabPanel("Count Plot", plotOutput("oncoplot_num", height = "auto")),
        tabPanel("Help", 
                 h4("📘 Instructions:"),
                 tags$ul(
                   tags$li("Upload CSV, paste data, or load the example file."),
                   tags$li("Ensure columns: MRN, Gene, and Mutation status."),
                   tags$li("Choose colors for each variant type."),
                   tags$li("Adjust plot size and click 'Generate Plots'."),
                   tags$li("Download PNGs once generated.")
                 )),
        tabPanel("Feedback",
                 h4("💬 Feedback / Contact"),
                 tags$p("If you have feature requests or find bugs, please reach out:"),
                 tags$ul(
                   tags$li("📧 Email: ", tags$a(href = "mailto:guruguhan@example.com", "guruguhan@example.com")),
                   tags$li("📝 Feedback Form: ", tags$a(href = "https://forms.gle/example", "Submit feedback here", target = "_blank"))
                 )
        )
      )
    )
  )
)

# ---------------- SERVER ----------------
server <- function(input, output, session) {
  
  # Reactive value for uploaded or example data
  df <- reactiveVal(NULL)
  
  # Load uploaded file
  observeEvent(input$datafile, {
    df(read_csv(input$datafile$datapath, show_col_types = FALSE))
  })
  
  # Load pasted data
  observeEvent(input$paste_data, {
    req(input$paste_data)
    if (nchar(trimws(input$paste_data)) > 0) {
      tryCatch({
        pasted_df <- read_csv(input$paste_data, show_col_types = FALSE)
        df(pasted_df)
        showNotification("Pasted data loaded successfully!", type = "message")
      }, error = function(e) {
        showNotification("Error parsing pasted data. Please check CSV format.", type = "error")
      })
    }
  })
  
  # Load example data
  observeEvent(input$load_example, {
    example_data <- data.frame(
      MRN = c("001", "001", "002", "002", "003", "003", "004", "004"),
      Gene = c("TP53", "EGFR", "KRAS", "TP53", "EGFR", "BRAF", "KRAS", "TP53"),
      `Mutation status` = c("Missense", "Gain", "Missense", "Loss", "Gain", "Missense", "VUS", "Loss")
    )
    df(example_data)
    showNotification("Example file loaded successfully!", type = "message")
  })
  
  # Reactive: extract variant types (depends on VUS setting)
  variants <- reactive({
    req(df())
    v <- unique(na.omit(df()$`Mutation status`))
    
    # If user chooses to treat VUS as negative, remove it from list
    if (input$vus_option == "negative") {
      v <- setdiff(v, "VUS")
    }
    v
  })
  
  # Dynamic color selectors (updates when VUS setting changes)
  output$colorSelectors <- renderUI({
    req(variants())
    tagList(
      lapply(variants(), function(v) {
        colourInput(inputId = paste0("col_", v),
                    label = paste("Color for", v),
                    value = sprintf("#%06X", sample(0:0xFFFFFF, 1)))
      })
    )
  })
  
  # Collect chosen colors
  userColors <- reactive({
    req(variants())
    cols <- sapply(variants(), function(v) input[[paste0("col_", v)]])
    names(cols) <- variants()
    cols
  })
  
  # --- Generate matrix ---
  generate_matrix <- function(df, vus_mode) {
    df <- df %>%
      separate_rows(Gene, `Mutation status`, sep = ";\\s*")
    
    # Handle VUS based on user selection
    if (vus_mode == "negative") {
      df <- df %>%
        mutate(`Mutation status` = ifelse(`Mutation status` == "VUS", "Negative", `Mutation status`))
    }
    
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
    mat[, c(which(patients_with_mut), which(!patients_with_mut)), drop = FALSE]
  }
  
  # --- Plot function ---
  plot_oncoprint <- function(mat, values, alt_colors, label_fmt) {
    nrow <- nrow(mat)
    ncol <- ncol(mat)
    
    # Plot colors hardcoded to light theme (white background, black text)
    bg_col <- "white"
    grid_col <- "grey90"
    text_col <- "black"
    
    par(bg = bg_col, col.axis = text_col, col.lab = text_col, col.main = text_col)
    par(mar = c(0.2, 3.5, 0.2, 7))
    
    plot(NA, NA, xlim = c(0.5, ncol + 15), ylim = c(0.5, nrow + 0.5),
         xaxt = 'n', yaxt = 'n', xlab = '', ylab = '', bty = 'n')
    axis(2, at = 1:nrow, labels = rownames(mat), las = 2, line = -2.5, tick = FALSE, cex.axis = 1.0)
    for (i in 1:nrow) for (j in 1:ncol)
      rect(j - 0.4, i - 0.4, j + 0.4, i + 0.4, col = grid_col, border = grid_col)
    for (i in 1:nrow) {
      for (j in 1:ncol) {
        s <- mat[i, j]
        if (!is.na(s) && s != "Negative") {
          col <- alt_colors[s]
          if (is.na(col)) col <- "grey50"
          rect(j - 0.4, i - 0.4, j + 0.4, i + 0.4, col = col, border = 'grey30')
        }
      }
      text(ncol + 2, i, sprintf(label_fmt, values[i]), col = 'black', adj = 0, cex = 1.1, font = 2)
    }
    par(xpd = TRUE)
    legend(ncol + 10, nrow + 0.5, legend = names(alt_colors), fill = alt_colors,
           cex = 0.9, bty = 'n', y.intersp = 1.1, xjust = 0, text.col = text_col)
    par(xpd = FALSE)
  }
  
  # Removed: Dark mode observer (observeEvent(input$darkmode, {...}))
  
  # ---- PLOT RENDERING with Progress ----
  observeEvent(input$generate, {
    req(df(), userColors())
    
    withProgress(message = "Generating plots...", value = 0.1, {
      mat <- generate_matrix(df(), input$vus_option)
      pct <- rowSums(!is.na(mat) & mat != "Negative") / ncol(mat) * 100
      counts <- rowSums(!is.na(mat) & mat != "Negative")
      o <- order(pct, decreasing = FALSE)
      mat <- mat[o, , drop = FALSE]
      pct <- pct[o]
      counts <- counts[o]
      
      incProgress(0.5, detail = "Drawing oncoprints...")
      output$oncoplot_pct <- renderPlot({
        plot_oncoprint(mat, pct, userColors(), "%.1f%%")
      }, height = function() { input$height * 80 })
      
      output$oncoplot_num <- renderPlot({
        plot_oncoprint(mat, counts, userColors(), "%d")
      }, height = function() { input$height * 80 })
      
      incProgress(1, detail = "Done!")
    })
  })
  
  # ---- DOWNLOADS ----
  output$download_pct <- downloadHandler(
    filename = function() "oncoplot_percent.png",
    content = function(file) {
      req(df(), userColors())
      mat <- generate_matrix(df(), input$vus_option)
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
    filename = function() "oncoplot_counts.png",
    content = function(file) {
      req(df(), userColors())
      mat <- generate_matrix(df(), input$vus_option)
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