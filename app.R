#===============================================================================
#' @title
#'   River profile viewer with cropping & navigation (Shiny app)
#' @author
#'   Juseth E. Chancay
#' @date
#'   2025-11-05
#' @description
#'   1. Load a directory of profile TXT files (e.g., 'seg_0000222.txt').
#'   2. Navigate profiles (Previous / Next) and visualize original vs LOESS-
#'      smoothed elevation curves.
#'   3. Interactively select a station-range via brush or numeric inputs.
#'   4. Save the cropped profile as either the original curve or its LOESS
#'      smoothed version, and automatically advance to the next profile.
#' @dependencies
#'   1. R packages: shiny (base 'stats' used for loess/predict)
#' @notes
#'   - UI labels remain in Spanish by design; only code comments are in English.
#===============================================================================

# app.R

library(shiny)

# ---- Utilities ---------------------------------------------------------------
#' Local LOESS smoother (degree 2) for profile elevations
#'
#' @param x numeric vector of station positions.
#' @param y numeric vector of elevations.
#' @param span numeric smoothing parameter (0, 1]; default 0.25.
#' @return numeric vector of fitted values at input x (ordered internally).
loess_smooth <- function(x, y, span = 0.25) {
  o  <- order(x); xl <- x[o]; yl <- y[o]
  fit <- stats::loess(yl ~ xl, span = span, degree = 2,
                      control = loess.control(surface = "direct"))
  stats::predict(fit, newdata = data.frame(xl = x))
}

#' Read a CSV profile ensuring required columns and station ordering
#'
#' @param path path to CSV; must include 'station' and 'elev' columns.
#' @return data.frame sorted by 'station'.
read_profile <- function(path) {
  df <- read.csv(path, check.names = FALSE)
  stopifnot(all(c("station", "elev") %in% names(df)))
  o <- order(df$station)
  df[o, ]
}

# ---- UI ----------------------------------------------------------------------
# Minimal fluid layout:
# - Sidebar: directory selection, optional jump-to number, LOESS span,
#   navigation, crop-range selection, and save buttons.
# - Main panel: plot with horizontal brush for selecting station range.
ui <- fluidPage(
  titlePanel("Perfiles de río: navegación y recorte"),
  sidebarLayout(
    sidebarPanel(
      # Directory selector and jump by number (e.g., 222 -> seg_0000222.txt)
      textInput("dir_path", "Directorio de perfiles (.txt)",
                value = "workspace/profiles"),
      fluidRow(
        column(
          7,
          numericInput("start_num", "Empezar en número", value = NA,
                       min = 1, step = 1)
        ),
        column(
          5,
          br(),
          actionButton("goto_start", "Ir", class = "btn-primary")
        )
      ),
      actionButton("load_dir", "Cargar directorio"),
      tags$hr(),

      # LOESS smoothing parameter
      sliderInput("span", "Suavizado LOESS (span)",
                  min = 0.10, max = 0.60, value = 0.25, step = 0.05),
      tags$hr(),

      # File info and progress indicators
      strong("Archivo actual:"), textOutput("cur_file", inline = TRUE),
      br(),
      textOutput("progress"),
      tags$hr(),

      # Navigation controls
      fluidRow(
        column(6, actionButton("btn_prev", "⟵ Anterior")),
        column(6, actionButton("btn_next", "Siguiente ⟶"))
      ),
      tags$hr(),

      # Cropping controls and save actions
      h4("Recorte y guardado"),
      fluidRow(
        column(6, numericInput("crop_min", "Station min", value = NA)),
        column(6, numericInput("crop_max", "Station max", value = NA))
      ),
      fluidRow(
        column(7,
               actionButton("set_from_brush",
                            "Usar selección del gráfico")),
        column(5,
               actionButton("reset_crop", "Reset rango"))
      ),
      tags$hr(),
      textInput("cut_dir", "Directorio de salida (recortes)",
                value = "workspace/profiles_cut"),
      fluidRow(
        column(6, actionButton("save_cut_orig", "Guardar recorte original",
                               class = "btn-success")),
        column(6, actionButton("save_cut_loess", "Guardar recorte loess_smooth",
                               class = "btn-warning"))
      ),
      br(), helpText("Al guardar un recorte, se avanza automáticamente.")
    ),
    mainPanel(
      # Horizontal brush to select a station range on the plot
      plotOutput("profilePlot", height = "520px",
                 brush = brushOpts(id = "profileBrush",
                                   direction = "x",
                                   resetOnNew = TRUE))
    )
  )
)

# ---- SERVER ------------------------------------------------------------------
# Server logic:
# - Manage the list of files and current index.
# - Provide navigation helpers (go to number, previous, next).
# - Load/plot current profile with LOESS overlay and optional crop highlight.
# - Apply brush to set crop range.
# - Save cropped profile (original or LOESS-smoothed) and advance.
server <- function(input, output, session) {

  rv <- reactiveValues(
    files = character(), idx = NA_integer_
  )

  # --- Navigation helpers -----------------------------------------------------
  # Jump to a specific 'seg_#######.txt' file by number if present in directory.
  goto_number <- function(n) {
    if (is.null(n) || is.na(n) || !length(rv$files)) return(FALSE)
    target <- sprintf("seg_%07d.txt", as.integer(n))
    idx <- which(basename(rv$files) == target)
    if (length(idx)) {
      rv$idx <- idx[1]
      showNotification(
        paste0("Iniciando en ", target, " (",
               rv$idx, "/", length(rv$files), ")"),
        type = "message"
      )
      TRUE
    } else {
      showNotification(
        paste0("No se encontró ", target, ". Se mantiene el archivo actual."),
        type = "warning"
      )
      FALSE
    }
  }

  # Advance to the next file (bounded at the end).
  go_next <- function() {
    if (is.na(rv$idx)) return()
    if (rv$idx < length(rv$files)) {
      rv$idx <- rv$idx + 1L
    } else {
      showNotification("Último archivo alcanzado.", type = "message")
    }
  }

  # Go back to the previous file (bounded at the start).
  go_prev <- function() {
    if (is.na(rv$idx)) return()
    if (rv$idx > 1L) {
      rv$idx <- rv$idx - 1L
    } else {
      showNotification("Ya estás en el primer archivo.", type = "message")
    }
  }

  # --- Load directory ---------------------------------------------------------
  # Read and sort TXT profiles; initialize crop range to the first file’s span.
  observeEvent(input$load_dir, {
    files <- list.files(input$dir_path, pattern = "\\.txt$", full.names = TRUE)
    files <- sort(files)
    if (!length(files)) {
      showNotification("No se encontraron .txt en el directorio.",
                       type = "error")
      return()
    }
    rv$files <- files
    rv$idx <- 1L

    # Initialize crop to full station range of the first profile.
    f0 <- rv$files[rv$idx]
    df0 <- tryCatch(read_profile(f0), error = function(e) NULL)
    if (!is.null(df0)) {
      rng <- range(df0$station, na.rm = TRUE)
      updateNumericInput(session, "crop_min", value = rng[1])
      updateNumericInput(session, "crop_max", value = rng[2])
    }

    # Optionally jump to the requested starting number
    if (!is.null(input$start_num) && !is.na(input$start_num)) {
      ok <- goto_number(input$start_num)
      if (!ok) {
        showNotification(paste("Cargados", length(files),
                               "archivos. Empezando en el primero."),
                         type = "message")
      }
    } else {
      showNotification(paste("Cargados", length(files), "archivos."),
                       type = "message")
    }
  })

  # Jump button to go to a specific numbered file at any time.
  observeEvent(input$goto_start, {
    if (!length(rv$files)) {
      showNotification("Primero carga el directorio.", type = "warning")
      return()
    }
    goto_number(input$start_num)
  })

  # Navigation buttons
  observeEvent(input$btn_next, { go_next() })
  observeEvent(input$btn_prev, { go_prev() })

  # When the current file changes, reset crop to that file's full station range.
  observe({
    req(rv$files, rv$idx, rv$idx <= length(rv$files))
    f  <- rv$files[rv$idx]
    df <- tryCatch(read_profile(f), error = function(e) NULL)
    if (is.null(df)) return()
    rng <- range(df$station, na.rm = TRUE)
    isolate({
      updateNumericInput(session, "crop_min", value = rng[1])
      updateNumericInput(session, "crop_max", value = rng[2])
    })
  })

  # Current file name and simple progress text.
  output$cur_file <- renderText({
    req(rv$files, rv$idx, rv$idx <= length(rv$files))
    basename(rv$files[rv$idx])
  })

  output$progress <- renderText({
    if (!length(rv$files) || is.na(rv$idx)) return("")
    paste0("Progreso: ", rv$idx, " / ", length(rv$files))
  })

  # --- Plot with crop highlighting and brush ---------------------------------
  # Draw original profile and LOESS curve; highlight selected crop range.
  output$profilePlot <- renderPlot({
    req(rv$files, rv$idx, rv$idx <= length(rv$files))
    f  <- rv$files[rv$idx]
    df <- read_profile(f)
    zs <- loess_smooth(df$station, df$elev, span = input$span)

    plot(df$station, df$elev, type = "n",
         xlab = "Station (m)", ylab = "Elevación (m)",
         main = paste0("Perfil: ", basename(f)))
    # LOESS (black)
    lines(df$station, zs, lwd = 2, col = "black")
    # Original: red line + points
    lines(df$station, df$elev, col = "red", lwd = 2)
    points(df$station, df$elev,
           pch = 16, cex = 0.6,
           col = adjustcolor("red", alpha.f = 0.7))

    # Vertical axis at station = 0 for reference
    abline(v = 0, lty = 3)

    # Crop range highlight
    stmin <- suppressWarnings(as.numeric(input$crop_min))
    stmax <- suppressWarnings(as.numeric(input$crop_max))
    if (is.finite(stmin) && is.finite(stmax)) {
      if (stmin > stmax) { tmp <- stmin; stmin <- stmax; stmax <- tmp }
      abline(v = c(stmin, stmax), col = "darkgreen", lty = 2)
      sel <- df$station >= stmin & df$station <= stmax
      if (any(sel)) {
        lines(df$station[sel], zs[sel],       col = "black", lwd = 2)
        lines(df$station[sel], df$elev[sel], col = "red3", lwd = 2)
      }
    }

    legend("topleft",
           legend = c("Original (línea + puntos)",
                      "Suavizado (LOESS)",
                      "Rango recorte"),
           col    = c("red", "black", "darkgreen"),
           lty    = c(1, 1, 2),
           lwd    = c(1.2, 2, 1.2),
           pch    = c(16, NA, NA),
           pt.cex = c(0.6, NA, NA),
           bty    = "n")
  })

  # Apply brush selection to set crop min/max from the plotted range.
  observeEvent(input$set_from_brush, {
    br <- input$profileBrush
    if (is.null(br)) {
      showNotification("No hay selección en el gráfico.", type = "warning")
      return()
    }
    stmin <- min(br$xmin, br$xmax, na.rm = TRUE)
    stmax <- max(br$xmin, br$xmax, na.rm = TRUE)
    updateNumericInput(session, "crop_min", value = stmin)
    updateNumericInput(session, "crop_max", value = stmax)
  })

  # Reset crop to the full station extent of the current file.
  observeEvent(input$reset_crop, {
    req(rv$files, rv$idx, rv$idx <= length(rv$files))
    f  <- rv$files[rv$idx]
    df <- tryCatch(read_profile(f), error = function(e) NULL)
    if (is.null(df)) return()
    rng <- range(df$station, na.rm = TRUE)
    updateNumericInput(session, "crop_min", value = rng[1])
    updateNumericInput(session, "crop_max", value = rng[2])
  })

  # ---- Save crop (original or LOESS) and advance -----------------------------
  # Helper to avoid code duplication; validates crop range and directory,
  # writes CSV with same filename into the chosen output directory, and
  # returns TRUE on success (caller advances to next file).
  save_crop <- function(which = c("original", "loess_smooth")) {
    which <- match.arg(which)
    req(rv$files, rv$idx, rv$idx <= length(rv$files))
    f  <- rv$files[rv$idx]
    df <- tryCatch(read_profile(f), error = function(e) NULL)
    if (is.null(df)) {
      showNotification("No se pudo leer el archivo actual.", type = "error")
      return(invisible(FALSE))
    }
    zs <- loess_smooth(df$station, df$elev, span = input$span)

    stmin <- suppressWarnings(as.numeric(input$crop_min))
    stmax <- suppressWarnings(as.numeric(input$crop_max))
    if (!is.finite(stmin) || !is.finite(stmax)) {
      showNotification("Define un rango válido (Station min/max).",
                       type = "warning")
      return(invisible(FALSE))
    }
    if (stmin > stmax) { tmp <- stmin; stmin <- stmax; stmax <- tmp }

    sel <- df$station >= stmin & df$station <= stmax
    if (!any(sel)) {
      showNotification("El rango seleccionado no contiene datos.",
                       type = "warning")
      return(invisible(FALSE))
    }

    out <- df[sel, , drop = FALSE]
    if (which == "loess_smooth") {
      out$elev <- zs[sel]
    }

    out_dir <- trimws(input$cut_dir)
    if (!nzchar(out_dir)) {
      showNotification("Especifica un directorio de salida.",
                       type = "error")
      return(invisible(FALSE))
    }
    out_dir <- normalizePath(out_dir, winslash = "/", mustWork = FALSE)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

    out_path <- file.path(out_dir, basename(f))  # keep same filename
    write.csv(out, out_path, row.names = FALSE)

    showNotification(
      paste("Recorte", if (which=="loess_smooth") "(loess)" else "(original)",
            "guardado en:", out_path),
      type = "message"
    )
    invisible(TRUE)
  }

  observeEvent(input$save_cut_orig, {
    ok <- save_crop("original")
    if (isTRUE(ok)) go_next()
  })

  observeEvent(input$save_cut_loess, {
    ok <- save_crop("loess_smooth")
    if (isTRUE(ok)) go_next()
  })
}

# ---- App ---------------------------------------------------------------------
shinyApp(ui, server)
#shiny::runApp("app.R")