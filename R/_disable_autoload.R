# Shiny would otherwise source every file in R/ a second time, after global.R,
# into the app's environment (shiny::loadSupport). global.R already sources the
# files this app uses, in the order they need; an older file left in this
# folder could otherwise replace current functions. Keep this file.
