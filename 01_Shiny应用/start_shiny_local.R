Sys.setenv(R_LIBS_USER = file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.6"))
shiny::runApp(".", host = "127.0.0.1", port = 3838, launch.browser = FALSE)
