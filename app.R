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
  # Start with a default theme. This will be dynamically updated by the server.
  theme = bs_theme(bootswatch = "flatly"),
  
  # --- HEADER ---
  tags$head(
  tags$style(HTML("
    .container, .container-fluid {
      padding-left: 0 !important;
      padding-right: 0 !important;
    }
  "))
  ),

  tags$div(
    class = "bg-primary text-white text-center p-3 mb-4 position-relative",
    tags$h2("🧬 Oncoprint Plot Generator", style = "font-weight: bold;"),
    tags$div(
      style = "position: absolute; top: 10px; right: 10px;",
      actionButton("theme_cosmo", icon = icon("sun"), label = NULL, class="btn-sm", title = "Light Theme"),
      actionButton("theme_darkly", icon = icon("moon"), label = NULL, class="btn-sm", title = "Dark Theme"),
      actionButton("theme_sketchy", icon = icon("pencil-ruler"), label = NULL, class="btn-sm", title = "Sketchy Theme")
    )
  ),
  
  # --- MAIN LAYOUT ---
  sidebarLayout(
    sidebarPanel(
      radioButtons("input_type", "Input Method:", 
                   choices = c("File Upload" = "file", "Paste Text" = "paste"), 
                   selected = "file", inline = TRUE),
      
      conditionalPanel(
        condition = "input.input_type == 'file'",
        fileInput("datafile", "Upload CSV File", accept = ".csv"),
        tags$small("Ensure columns are: patient_id, Gene, Mutation status."),
        hr(),
        p("Or, load a sample dataset:", style = "margin-top: 10px;"),
        actionButton("load_example", "Load Example File", icon = icon("file-upload"))
      ),
      
      conditionalPanel(
        condition = "input.input_type == 'paste'",
        textAreaInput("paste_data", "Paste your data (CSV format):", 
                      rows = 8, 
                      placeholder = "Paste CSV data here...\npatient_id,Gene,Mutation status\n001,TP53,Missense\n002,KRAS,Gain\n001,EGFR,Missense")
      ),
      
      hr(),
      
      radioButtons("vus_option", "How should VUS be handled?",
                   choices = c("Plot as separate variant" = "plot",
                               "Treat as Negative" = "negative"),
                   selected = "negative"),
      
      uiOutput("colorSelectors"),

      fluidRow(
        column(6, numericInput("width", "Width (in)", 12.5, min = 3, step = 0.5)),
        column(6, numericInput("height", "Height (in)", 5, min = 2, step = 0.5))
      ),
      sliderInput("legend_x", "Legend Horizontal Position", min = 5, max = 20, value = 6, step = 1),
      hr(),
      downloadButton("download_pct", "Download % Plot"),
      downloadButton("download_num", "Download Count Plot")
    ),
    
    mainPanel(
      tabsetPanel(
        tabPanel("Percent Altered Plot", uiOutput("plot_ui_pct")),
        tabPanel("Count Plot", uiOutput("plot_ui_num")),
        tabPanel("Help", 
              h4("📘 How to Use This App"),
              tags$ol(
                tags$li("Choose your input method: upload a CSV file, paste your data, or load a sample dataset."),
                tags$li("Ensure your data has the columns: patient_id, Gene, and Mutation status."),
                tags$li("Use the sidebar to assign colors to each variant type."),
                tags$li("Adjust the plot dimensions and legend position as needed."),
                tags$li("Switch themes using the buttons at the top-right for better visibility."),
                tags$li("View the generated plots under each tab."),
                tags$li("Download plots as high-resolution PNGs using the buttons below the sidebar.")
              ),
              tags$p("💡 Tip: VUS (Variants of Uncertain Significance) can be excluded or shown as a separate category using the VUS option.")
                ),
        tabPanel("Feedback",
                 h4("💬 Feedback / Contact"),
                 tags$p("If you have feature requests or find bugs, please reach out:"),
                 tags$ul(
                   tags$li("📧 Email: ", tags$a(href = "mailto:guruguhan@ssnccpr.org", "guruguhan@ssnccpr.com")),
                   tags$li("📝 Feedback Form: ", tags$a(href = "https://forms.gle/8hm5MzMsU1zMS5gW9", "Submit feedback here", target = "_blank"))
                 )
        )
      )
    )
  )
)

# ---------------- SERVER ----------------
server <- function(input, output, session) { 
  
  # --- THEME CONTROLS ---
  # A reactive value to hold the current theme object for other parts of the app to use
  active_theme <- reactiveVal(bs_theme(bootswatch = "cosmo"))

  # Observers to update the theme using session$setCurrentTheme
  observeEvent(input$theme_cosmo, { 
    theme <- bs_theme(bootswatch = "cosmo")
    session$setCurrentTheme(theme)
    active_theme(theme)
  })
  observeEvent(input$theme_darkly, { 
    theme <- bs_theme(bootswatch = "darkly")
    session$setCurrentTheme(theme)
    active_theme(theme)
  })
  observeEvent(input$theme_sketchy, { 
    theme <- bs_theme(bootswatch = "sketchy")
    session$setCurrentTheme(theme)
    active_theme(theme)
  })

  # Helper to create valid Shiny input IDs from variant names
  sanitize_for_id <- function(text) {
    gsub("[^a-zA-Z0-9]", "_", text)
  }

  # Reactive value for uploaded or example data
  df <- reactiveVal(NULL)
  
  # Load uploaded file
  observeEvent(input$datafile, { 
    df(read_csv(input$datafile$datapath, show_col_types = FALSE))
  })
  
  # Load pasted data
  observeEvent(input$paste_data, { 
    req(input$paste_data)
    pasted_text <- trimws(input$paste_data)
    
    if (nchar(pasted_text) > 0) {
      tryCatch({
        if (grepl("\t", pasted_text)) {
          pasted_df <- read_tsv(pasted_text, show_col_types = FALSE)
          notification_msg <- "Pasted tab-separated data loaded successfully!"
        } else {
          pasted_df <- read_csv(pasted_text, show_col_types = FALSE)
          notification_msg <- "Pasted comma-separated data loaded successfully!"
        }
        df(pasted_df)
        showNotification(notification_msg, type = "message")
      }, error = function(e) {
        showNotification("Error parsing pasted data. Please check format (CSV or TSV).", type = "error")
      })
    }
  })
  
  # Load example data
  observeEvent(input$load_example, { 
    example_data <- data.frame(
      patient_id = c("001", "001", "002", "002", "003", "003", "004", "004", "005", "005", "006", "007", "008", "008", "009", "010", "010", "011", "012"),
      Gene = c("TP53", "EGFR", "KRAS", "TP53", "EGFR", "BRAF", "KRAS", "TP53", "PIK3CA", "APC", "BRAF", "TP53", "EGFR", "KRAS", "APC", "PIK3CA", "TP53", "KRAS", "BRAF"),
      `Mutation status` = c("Missense", "Gain", "Missense", "Loss", "Gain", "Missense", "VUS", "Loss", "Missense", "Loss", "VUS", "Missense", "Gain", "Gain", "Missense", "Loss", "VUS", "Missense", "Gain"),
      check.names = FALSE
    )
    df(example_data)
    showNotification("Example file loaded successfully!", type = "message")
  })
  
  # Reactive: extract variant types (depends on VUS setting)
  variants <- reactive({ 
    req(df())
    v <- unique(na.omit(df()$`Mutation status`))
    if (input$vus_option == "negative") {
      v <- setdiff(v, "VUS")
    }
    setdiff(v, "Negative")
  })
  
  # Dynamic color selectors (updates when VUS setting changes)
  output$colorSelectors <- renderUI({ 
    req(variants())
    palette <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF", "#999999")
    tagList(
      lapply(seq_along(variants()), function(i) {
        v <- variants()[i]
        colourInput(inputId = paste0("col_", sanitize_for_id(v)),
                    label = paste("Color for", v),
                    value = palette[((i - 1) %% length(palette)) + 1])
      })
    )
  })
  
  # Collect chosen colors
  userColors <- reactive({ 
    req(variants())
    palette <- c("#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF", "#999999")
    cols <- list()
    for (i in seq_along(variants())) {
      v_raw <- variants()[i]
      v_sanitized <- sanitize_for_id(v_raw)
      input_val <- input[[paste0("col_", v_sanitized)]]
      if (is.null(input_val) || input_val == "") {
        cols[[v_raw]] <- palette[((i - 1) %% length(palette)) + 1]
      } else {
        cols[[v_raw]] <- input_val
      }
    }
    unlist(cols)
  })
  
  # --- Generate matrix ---
  generate_matrix <- function(df, vus_mode) {
    df <- df %>% separate_rows(Gene, `Mutation status`, sep = ";\\s*")
    if (vus_mode == "negative") {
      df <- df %>% mutate(`Mutation status` = ifelse(`Mutation status` == "VUS", "Negative", `Mutation status`))
    }
    genes <- unique(na.omit(df$Gene))
    patients <- unique(df$patient_id)
    mat <- matrix(NA, nrow = length(genes), ncol = length(patients), dimnames = list(genes, patients))
    for (i in seq_len(nrow(df))) {
      g <- df$Gene[i]
      p <- df$patient_id[i]
      s <- df$`Mutation status`[i]
      if (!is.na(g) && !is.na(s) && s != "") {
        mat[g, p] <- s
      }
    }
    patients_with_mut <- colSums(!is.na(mat) & mat != "Negative") > 0
    mat[, c(which(patients_with_mut), which(!patients_with_mut)), drop = FALSE]
  }
  
  # --- Plot function ---
  plot_oncoprint <- function(mat, values, alt_colors, label_fmt, legend_x_offset, theme) {
    req(theme)
    # Get colors from the active Bootstrap theme
    theme_colors <- bs_get_variables(theme, c("bg", "fg", "gray-300", "gray-600"))
    
    nrow <- nrow(mat)
    ncol <- ncol(mat)
    
    par(bg = theme_colors["bg"], col.axis = theme_colors["fg"], col.lab = theme_colors["fg"], col.main = theme_colors["fg"], font.axis = 2)
    par(mar = c(0.2, 3.5, 0.2, 7))
    
    plot(NA, NA, xlim = c(0.5, ncol + 25), ylim = c(0.5, nrow + 0.5), xaxt = 'n', yaxt = 'n', xlab = '', ylab = '', bty = 'n')
    axis(2, at = 1:nrow, labels = rownames(mat), las = 2, line = -2.5, tick = FALSE, cex.axis = 1.0)
    for (i in 1:nrow) for (j in 1:ncol)
      rect(j - 0.4, i - 0.4, j + 0.4, i + 0.4, col = theme_colors["gray-300"], border = theme_colors["gray-300"])
    for (i in 1:nrow) {
      for (j in 1:ncol) {
        s <- mat[i, j]
        if (!is.na(s) && s != "Negative") {
          col <- alt_colors[s]
          if (is.na(col)) col <- "grey50"
          rect(j - 0.4, i - 0.4, j + 0.4, i + 0.4, col = col, border = theme_colors["gray-600"])
        }
      }
      text(ncol + 2, i, sprintf(label_fmt, values[i]), col = theme_colors["fg"], adj = 0, cex = 1.1, font = 2)
    }
    par(xpd = TRUE)
    legend(ncol + legend_x_offset, nrow + 0.5, legend = names(alt_colors), fill = alt_colors, cex = 1.1, bty = 'n', y.intersp = 1.1, xjust = 0, text.col = theme_colors["fg"])
    par(xpd = FALSE)
  }
  
  # ---- REACTIVE PLOT DATA & RENDERING ----
  reac_data <- reactive({ 
    req(df(), userColors())
    mat <- generate_matrix(df(), input$vus_option)
    if (ncol(mat) == 0) {
      pct <- numeric(nrow(mat))
      counts <- numeric(nrow(mat))
    } else {
      pct <- rowSums(!is.na(mat) & mat != "Negative") / ncol(mat) * 100
      counts <- rowSums(!is.na(mat) & mat != "Negative")
    }
    o <- order(pct, decreasing = FALSE)
    list(mat = mat[o, , drop = FALSE], pct = pct[o], counts = counts[o], colors = userColors())
  })

  output$plot_ui_pct <- renderUI({ 
    plot_width <- paste0(input$width * 80, "px")
    plot_height <- paste0(input$height * 80, "px")
    plotOutput("oncoplot_pct", width = plot_width, height = plot_height)
  })

  output$plot_ui_num <- renderUI({ 
    plot_width <- paste0(input$width * 80, "px")
    plot_height <- paste0(input$height * 80, "px")
    plotOutput("oncoplot_num", width = plot_width, height = plot_height)
  })

  output$oncoplot_pct <- renderPlot({ 
    plot_data <- reac_data()
    plot_oncoprint(plot_data$mat, plot_data$pct, plot_data$colors, "%.1f%%", input$legend_x, active_theme())
  })

  output$oncoplot_num <- renderPlot({ 
    plot_data <- reac_data()
    plot_oncoprint(plot_data$mat, plot_data$counts, plot_data$colors, "%d", input$legend_x, active_theme())
  })
  
  # ---- DOWNLOADS ----
  output$download_pct <- downloadHandler(
    filename = function() "oncoplot_percent.png",
    content = function(file) {
      plot_data <- reac_data()
      png(file, width = input$width, height = input$height, units = "in", res = 300)
      # For downloads, we don't have a dynamic theme, so we plot with a default light theme
      plot_oncoprint(plot_data$mat, plot_data$pct, plot_data$colors, "%.1f%%", input$legend_x, bs_theme(bootswatch = "cosmo"))
      dev.off()
    }
  )
  
  output$download_num <- downloadHandler(
    filename = function() "oncoplot_counts.png",
    content = function(file) {
      plot_data <- reac_data()
      png(file, width = input$width, height = input$height, units = "in", res = 300)
      plot_oncoprint(plot_data$mat, plot_data$counts, plot_data$colors, "%d", input$legend_x, bs_theme(bootswatch = "cosmo"))
      dev.off()
    }
  )
}

# ---------------- RUN ----------------
shinyApp(ui, server)