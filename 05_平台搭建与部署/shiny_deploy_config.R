# R Shiny Deployment Configuration

# Set up authentication for deploying to RStudio Connect or shinyapps.io
rsconnect::setAccountInfo(
  name = 'ibdbioinfo',
  token = '0E84BAE7392CE7C09D0DD2D1E48FA9A1',
  secret = 'o9mKv5252U/0GPH7byppNO58LSfHUJdN3p4Mte7j'
)

# To deploy the IBD-BloodOmics Shiny app:
# rsconnect::deployApp("app.R", appName = "IBD-BloodOmics")
