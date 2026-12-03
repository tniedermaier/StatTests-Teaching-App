# The only R package required by this Shiny teaching app is shiny.
# rocker/shiny includes R and shiny; we run the app directly instead of running
# a second Shiny Server process. 4.5.3 is a published, versioned Docker tag.
FROM rocker/shiny:4.5.3

WORKDIR /app
COPY --chown=shiny:shiny app.R /app/app.R
USER shiny

EXPOSE 3838
CMD ["R", "-e", "shiny::runApp('/app', host='0.0.0.0', port=as.integer(Sys.getenv('PORT', '3838')))"]
