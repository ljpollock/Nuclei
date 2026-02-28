# =============================================================================
# Interactive Metapopulation Model Visualization
# Shiny App with Leaflet Maps
# =============================================================================

library(shiny)
library(leaflet)
library(sf)
library(dplyr)
library(ggplot2)

# =============================================================================
# LOAD DATA
# =============================================================================

# Load hex grid results
hex_data <- readRDS("metapop_hexgrid_future_results.rds")

# Load hex geometries for each scale
hex_sf_10km <- st_read("hex_patches_future_10km.gpkg", quiet = TRUE)
hex_sf_20km <- st_read("hex_patches_future_20km.gpkg", quiet = TRUE)
hex_sf_100km <- st_read("hex_patches_future_100km.gpkg", quiet = TRUE)

hex_geometries <- list(
  "10km" = hex_sf_10km,
  "20km" = hex_sf_20km,
  "100km" = hex_sf_100km
)

# =============================================================================
# UI
# =============================================================================

ui <- fluidPage(
  
  # Custom CSS
  tags$head(
    tags$style(HTML("
      .main-header { 
        background: linear-gradient(135deg, #1a1a2e 0%, #16213e 100%);
        color: white;
        padding: 20px;
        margin-bottom: 20px;
        border-radius: 10px;
      }
      .main-header h1 { margin: 0; font-size: 28px; }
      .main-header p { margin: 5px 0 0 0; opacity: 0.8; }
      .control-panel {
        background: #f8f9fa;
        padding: 20px;
        border-radius: 10px;
        margin-bottom: 20px;
      }
      .stats-box {
        background: white;
        padding: 15px;
        border-radius: 8px;
        box-shadow: 0 2px 4px rgba(0,0,0,0.1);
        text-align: center;
        margin-bottom: 10px;
      }
      .stats-box h4 { margin: 0; color: #666; font-size: 12px; }
      .stats-box .value { font-size: 24px; font-weight: bold; color: #333; }
      .nucleus-count { color: #28a745; }
      .at-risk-count { color: #dc3545; }
      .leaflet-container { border-radius: 10px; }
    "))
  ),
  
  # Header
  div(class = "main-header",
      h1("Metapopulation Nuclei Explorer"),
      p("Interactive visualization of colonization credits, extinction debts, and climate change impacts")
  ),
  
  # Main layout
  fluidRow(
    
    # Control Panel
    column(3,
      div(class = "control-panel",
        h4("Controls"),
        
        selectInput("species", "Species:",
                    choices = c("Warm-adapted" = "warm_adapted",
                                "Cool-adapted" = "cool_adapted",
                                "Generalist" = "generalist"),
                    selected = "cool_adapted"),
        
        selectInput("scale", "Patch Scale:",
                    choices = c("10 km" = "10km",
                                "20 km" = "20km",
                                "100 km" = "100km"),
                    selected = "20km"),
        
        selectInput("variable", "Map Variable:",
                    choices = c("Equilibrium (Current)" = "p_eq_current",
                                "Equilibrium (Future)" = "p_eq_future",
                                "Equilibrium Change" = "p_eq_change",
                                "Current Nuclei" = "nucleus_current",
                                "Future Nuclei" = "nucleus_future",
                                "Climate Change Nuclei" = "nucleus_cc",
                                "At-Risk Populations" = "at_risk",
                                "Trajectory" = "trajectory",
                                "Disequilibrium State" = "state_current"),
                    selected = "nucleus_current"),
        
        hr(),
        
        h4("Summary Statistics"),
        
        div(class = "stats-box",
            h4("Total Patches"),
            div(class = "value", textOutput("n_patches", inline = TRUE))
        ),
        
        div(class = "stats-box",
            h4("Currently Present"),
            div(class = "value", textOutput("n_present", inline = TRUE))
        ),
        
        div(class = "stats-box",
            h4("Current Nuclei"),
            div(class = "value nucleus-count", textOutput("n_nuclei", inline = TRUE))
        ),
        
        div(class = "stats-box",
            h4("Climate Change Nuclei"),
            div(class = "value nucleus-count", textOutput("n_cc_nuclei", inline = TRUE))
        ),
        
        div(class = "stats-box",
            h4("At-Risk Patches"),
            div(class = "value at-risk-count", textOutput("n_at_risk", inline = TRUE))
        )
      )
    ),
    
    # Main Panel
    column(9,
      
      # Map
      leafletOutput("map", height = "500px"),
      
      br(),
      
      # Bottom row: charts
      fluidRow(
        column(6,
          plotOutput("equilibrium_plot", height = "300px")
        ),
        column(6,
          plotOutput("comparison_plot", height = "300px")
        )
      )
    )
  )
)

# =============================================================================
# SERVER
# =============================================================================

server <- function(input, output, session) {
  
  # Reactive: filtered data
  filtered_data <- reactive({
    hex_data %>%
      filter(species == input$species, scale == input$scale)
  })
  
  # Reactive: hex sf with data joined
  hex_with_data <- reactive({
    data <- filtered_data()
    geom <- hex_geometries[[input$scale]]
    
    geom %>%
      left_join(
        data %>% select(patch_id, p_eq_current, p_eq_future, p_eq_change,
                        nucleus_current, nucleus_future, nucleus_cc, at_risk,
                        trajectory, state_current, present, colonization = col_current,
                        extinction = ext_current),
        by = "patch_id"
      )
  })
  
  # Summary statistics
  output$n_patches <- renderText({
    format(nrow(filtered_data()), big.mark = ",")
  })
  
  output$n_present <- renderText({
    format(sum(filtered_data()$present, na.rm = TRUE), big.mark = ",")
  })
  
  output$n_nuclei <- renderText({
    format(sum(filtered_data()$nucleus_current, na.rm = TRUE), big.mark = ",")
  })
  
  output$n_cc_nuclei <- renderText({
    format(sum(filtered_data()$nucleus_cc, na.rm = TRUE), big.mark = ",")
  })
  
  output$n_at_risk <- renderText({
    format(sum(filtered_data()$at_risk, na.rm = TRUE), big.mark = ",")
  })
  
  # Leaflet map
  output$map <- renderLeaflet({
    leaflet() %>%
      addProviderTiles(providers$CartoDB.Positron) %>%
      setView(lng = -119.5, lat = 37.5, zoom = 6)
  })
  
  # Update map when inputs change
  observe({
    hex_sf <- hex_with_data()
    var <- input$variable
    
    # Handle different variable types
    if (var %in% c("nucleus_current", "nucleus_future", "nucleus_cc", "at_risk")) {
      # Boolean variables
      hex_sf$map_value <- as.character(hex_sf[[var]])
      
      colors <- if (var == "at_risk") {
        c("FALSE" = "#f0f0f0", "TRUE" = "#ff1744")
      } else if (var == "nucleus_cc") {
        c("FALSE" = "#f0f0f0", "TRUE" = "#00e676")
      } else {
        c("FALSE" = "#f0f0f0", "TRUE" = "#00bfa5")
      }
      
      pal <- colorFactor(colors, domain = c("FALSE", "TRUE"))
      
      leafletProxy("map") %>%
        clearShapes() %>%
        addPolygons(
          data = hex_sf,
          fillColor = ~pal(map_value),
          fillOpacity = 0.7,
          color = "#666",
          weight = 0.5,
          popup = ~paste0(
            "<b>Patch ID:</b> ", patch_id, "<br>",
            "<b>Present:</b> ", present, "<br>",
            "<b>p* (current):</b> ", round(p_eq_current, 3), "<br>",
            "<b>p* (future):</b> ", round(p_eq_future, 3), "<br>",
            "<b>Change:</b> ", round(p_eq_change, 3), "<br>",
            "<b>Nucleus (current):</b> ", nucleus_current, "<br>",
            "<b>CC Nucleus:</b> ", nucleus_cc, "<br>",
            "<b>At-Risk:</b> ", at_risk
          )
        )
      
    } else if (var == "trajectory") {
      # Categorical
      colors <- c("improving" = "#00e676", "declining" = "#ff1744",
                  "stable_favorable" = "#2979ff", "stable_unfavorable" = "#e0e0e0")
      pal <- colorFactor(colors, domain = names(colors))
      
      leafletProxy("map") %>%
        clearShapes() %>%
        addPolygons(
          data = hex_sf,
          fillColor = ~pal(trajectory),
          fillOpacity = 0.7,
          color = "#666",
          weight = 0.5,
          popup = ~paste0(
            "<b>Patch ID:</b> ", patch_id, "<br>",
            "<b>Trajectory:</b> ", trajectory, "<br>",
            "<b>p* (current):</b> ", round(p_eq_current, 3), "<br>",
            "<b>p* (future):</b> ", round(p_eq_future, 3)
          )
        ) %>%
        addLegend("bottomright", pal = pal, values = hex_sf$trajectory,
                  title = "Trajectory", opacity = 0.7, layerId = "legend")
      
    } else if (var == "state_current") {
      # Categorical
      colors <- c("extinction_debt" = "#ff1744", "colonization_credit" = "#00e676",
                  "stable_presence" = "#2979ff", "stable_absence" = "#e0e0e0")
      pal <- colorFactor(colors, domain = names(colors))
      
      leafletProxy("map") %>%
        clearShapes() %>%
        addPolygons(
          data = hex_sf,
          fillColor = ~pal(state_current),
          fillOpacity = 0.7,
          color = "#666",
          weight = 0.5,
          popup = ~paste0(
            "<b>Patch ID:</b> ", patch_id, "<br>",
            "<b>State:</b> ", state_current, "<br>",
            "<b>Present:</b> ", present, "<br>",
            "<b>p* (current):</b> ", round(p_eq_current, 3)
          )
        ) %>%
        addLegend("bottomright", pal = pal, values = hex_sf$state_current,
                  title = "State", opacity = 0.7, layerId = "legend")
      
    } else {
      # Continuous variables
      hex_sf$map_value <- hex_sf[[var]]
      
      if (var == "p_eq_change") {
        pal <- colorNumeric(c("#ff1744", "#ffffff", "#00e676"), 
                            domain = c(-0.15, 0.15))
      } else {
        pal <- colorNumeric(c("#6a1b9a", "#e91e63", "#ff9800", "#ffeb3b"), domain = c(0, 1))
      }
      
      leafletProxy("map") %>%
        clearShapes() %>%
        clearControls() %>%
        addPolygons(
          data = hex_sf,
          fillColor = ~pal(map_value),
          fillOpacity = 0.7,
          color = "#666",
          weight = 0.5,
          popup = ~paste0(
            "<b>Patch ID:</b> ", patch_id, "<br>",
            "<b>", var, ":</b> ", round(map_value, 3), "<br>",
            "<b>Present:</b> ", present
          )
        ) %>%
        addLegend("bottomright", pal = pal, values = hex_sf$map_value,
                  title = var, opacity = 0.7, layerId = "legend")
    }
  })
  
  # Equilibrium distribution plot
  output$equilibrium_plot <- renderPlot({
    data <- filtered_data()
    
    ggplot(data, aes(x = p_eq_current)) +
      geom_histogram(aes(fill = "Current"), alpha = 0.6, bins = 30) +
      geom_histogram(aes(x = p_eq_future, fill = "Future"), alpha = 0.6, bins = 30) +
      geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray40") +
      scale_fill_manual(values = c("Current" = "#007bff", "Future" = "#dc3545")) +
      labs(
        title = "Equilibrium Probability Distribution",
        x = "Equilibrium Probability p*",
        y = "Count",
        fill = "Time"
      ) +
      theme_minimal() +
      theme(legend.position = "bottom")
  })
  
  # Comparison plot: current vs future
  output$comparison_plot <- renderPlot({
    data <- filtered_data()
    
    # Sample if too many points
    if (nrow(data) > 1000) {
      set.seed(42)
      data <- sample_n(data, 1000)
    }
    
    ggplot(data, aes(x = p_eq_current, y = p_eq_future, color = trajectory)) +
      geom_point(alpha = 0.6, size = 2) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "gray40") +
      scale_color_manual(values = c("improving" = "#28a745", "declining" = "#dc3545",
                                     "stable_favorable" = "#007bff", 
                                     "stable_unfavorable" = "#999999")) +
      labs(
        title = "Current vs Future Equilibrium",
        x = "Current p*",
        y = "Future p* (2011-2040)",
        color = "Trajectory"
      ) +
      theme_minimal() +
      theme(legend.position = "bottom") +
      coord_fixed()
  })
}

# =============================================================================
# RUN APP
# =============================================================================

shinyApp(ui = ui, server = server)
