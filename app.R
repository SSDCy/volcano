library(shiny)
library(ggplot2)
library(dplyr)

ui <- fluidPage(
  titlePanel("植物蛋白质组火山图分析平台"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      fileInput("file_upload", "上传 TXT 原始数据", accept = c(".txt", ".tsv")),
      numericInput("fc_up", "显著上调：FC 大于", value = 1.2, min = 1, step = 0.1),
      numericInput("fc_down", "显著下调：FC 小于", value = 0.84, min = 0, max = 1, step = 0.01),
      numericInput("p_cut", "Pvalue 小于", value = 0.05, min = 0.0001, max = 1, step = 0.01),
      hr(),
      uiOutput("select_period"),
      hr(),
      helpText("上传文件 → 设置阈值 → 选择时期 → 自动出图")
    ),
    mainPanel(
      h3(textOutput("status_text"), style = "color:#1a73e8; font-weight:bold;"),
      plotOutput("volcano_plot", height = "600px")
    )
  )
)

server <- function(input, output, session) {
  
  output$status_text <- renderText({
    if (is.null(input$file_upload)) {
      return("请上传数据文件")
    }
    "文件已上传，请选择时期"
  })
  
  raw_data <- reactive({
    req(input$file_upload)
    data <- read.delim(input$file_upload$datapath, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
    
    clean_data <- data %>%
      filter(is.na(Reverse) | Reverse != "+") %>%
      filter(!grepl("^CON_", `Protein IDs`)) %>%
      mutate(`Master protein IDs` = sub(";.*", "", `Protein IDs`), .after = `Majority protein IDs`)
    
    lfq_cols <- grep("^LFQ intensity", colnames(clean_data), value = TRUE)
    group_names_full <- sub("LFQ intensity ", "", lfq_cols)
    group_base <- sub("-[0-9]+$", "", group_names_full)
    WT_group <- group_base[grepl("WT", group_base)][1]
    treat_groups <- unique(group_base[!grepl("WT", group_base)])
    
    list(
      clean_data = clean_data,
      lfq_cols = lfq_cols,
      WT_group = WT_group,
      treat_groups = treat_groups
    )
  })
  
  output$select_period <- renderUI({
    tryCatch({
      selectInput("selected_period", "选择时期", choices = raw_data()$treat_groups)
    }, error = function(e) {
      helpText("请上传正确格式的数据文件")
    })
  })
  
  plot_data <- reactive({
    req(raw_data(), input$selected_period)
    d <- raw_data()
    g <- input$selected_period
    
    lfq_cols <- d$lfq_cols
    wt_str <- d$WT_group
    treat_str <- g
    
    wt_cols <- grep(paste0("LFQ intensity ", wt_str, "-"), lfq_cols, value = TRUE)
    treat_cols <- grep(paste0("LFQ intensity ", treat_str, "-"), lfq_cols, value = TRUE)
    
    df <- d$clean_data
    
    df$mean_wt <- rowMeans(df[, wt_cols, drop = FALSE], na.rm = TRUE)
    df$mean_tr <- rowMeans(df[, treat_cols, drop = FALSE], na.rm = TRUE)
    df$FC <- df$mean_tr / df$mean_wt
    df$log2FC <- log2(df$FC + 1e-10)
    
    df$p <- apply(df, 1, function(row) {
      wt_v <- as.numeric(row[wt_cols])
      tr_v <- as.numeric(row[treat_cols])
      wt_v <- wt_v[!is.na(wt_v)]
      tr_v <- tr_v[!is.na(tr_v)]
      if (length(wt_v) < 2 | length(tr_v) < 2) return(1)
      tryCatch(t.test(wt_v, tr_v)$p.value, error = function(e) 1)
    })
    
    df$log10P <- -log10(df$p + 1e-10)
    
    fc_up <- input$fc_up
    fc_down <- input$fc_down
    p_cut <- input$p_cut
    
    df$regulation <- case_when(
      df$FC > fc_up & df$p < p_cut ~ "Up",
      df$FC < fc_down & df$p < p_cut ~ "Down",
      TRUE ~ "NS"
    )
    
    df
  })
  
  output$volcano_plot <- renderPlot({
    tryCatch({
      req(plot_data())
      df <- plot_data()
      
      cnt_up <- sum(df$regulation == "Up", na.rm = TRUE)
      cnt_down <- sum(df$regulation == "Down", na.rm = TRUE)
      
      ggplot(df, aes(log2FC, log10P)) +
        geom_point(color = case_when(
          df$regulation == "Up" ~ "#FF0000",
          df$regulation == "Down" ~ "#0000FF",
          TRUE ~ "#7f7e83"
        ), size = 1.5, alpha = 0.7) +
        geom_vline(xintercept = log2(input$fc_up), linetype = "dashed", color = "gray50") +
        geom_vline(xintercept = log2(input$fc_down), linetype = "dashed", color = "gray50") +
        geom_hline(yintercept = -log10(input$p_cut), linetype = "dashed", color = "gray50") +
        annotate("text", x = -4.5, y = 7.2, label = cnt_down, color = "#0000FF", fontface = "bold", size = 5, hjust = 1) +
        annotate("text", x = 4.5, y = 7.2, label = cnt_up, color = "#FF0000", fontface = "bold", size = 5, hjust = 0) +
        coord_cartesian(xlim = c(-6, 6), ylim = c(0, 8)) +
        labs(title = input$selected_period, x = expression(Log[2]~FC), y = expression(-Log[10]~Pvalue)) +
        theme_bw() +
        theme(
          plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
          axis.title = element_text(size = 12, face = "bold")
        )
    }, error = function(e) {
      plot(0:1, 0:1, type = "n", axes = FALSE, xlab = "", ylab = "")
      text(0.5, 0.5, "数据解析中", cex = 1.5, col = "red")
    })
  }, height = 600)
}

shinyApp(ui, server)