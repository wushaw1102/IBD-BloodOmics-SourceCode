# ============================================
# IBD-BloodOmics - shinyapps.io 部署脚本
# 请根据实际情况修改路径和应用名
# ============================================

library(rsconnect)

# ===== 1. 设置认证信息 =====
# ⚠️ 注意：以下token是示例账号的凭证，实际使用时需要替换为您自己的
rsconnect::setAccountInfo(
  name = 'ibdbioinfo',           # 任意您选择的账号名称
  token = '0E84BAE7392CE7C09D0DD2D1E48FA9A1',  # 🔑 Token
  secret = 'o9mKv5252U/0GPH7byppNO58LSfHUJdN3p4Mte7j'   # 🔑 Secret
)

# (可选) 验证连接
cat("\n🔍 测试连接（会尝试上传一个测试应用）...\n")
tryCatch({
  rsconnect::deployApp(appDir = ".", appName = "shiny-test-check", forced = TRUE, silent = TRUE)
  cat("✓ 认证连接正常！\n")
  # 清理测试应用
  rsconnect::removeApp(appName = "shiny-test-check", forced = TRUE)
}, error = function(e) {
  cat("⚠️ 连接测试失败: ", e$message, "\n")
  cat("请检查您的token和secret是否正确。\n")
})

# ===== 2. 执行实际部署 =====
app_path <- "C:/7.22_GEO_IBD/搭建在线平台/"  # 📁 请修改为您的实际路径
app_name <- "IBD-BloodOmics"                  # 🔤 应用名（全球唯一）

cat("\n" , "=" , 60 , "\n")
cat("开始部署 IBD-BloodOmics Shiny 应用到 shinyapps.io...\n")
cat("应用路径: ", app_path, "\n")
cat("应用名称: ", app_name, "\n")
cat("=" , 60 , "\n\n")

tryCatch({
  result <- rsconnect::deployApp(
    appDir = app_path,
    appName = app_name,
    server = "https://www.shinyapps.io",
    logFile = "deploy.log"
  )
  
  cat("\n✅ 部署成功！\n")
  cat("您的应用现在可在以下地址访问:\n")
  cat("https://", result$appUrl, "\n\n")
  
  cat("📱 分享给他人或用手机打开这个链接即可使用。\n\n")
  
}, error = function(e) {
  cat("\n❌ 部署失败！错误信息：\n", e$message, "\n\n")
  cat("建议解决方案：\n")
  cat("1. 确保所有必需包已安装：install.packages(c('shiny','DT','ggplot2','reshape2','scales','grepel','jsonlite','openxlsx'))\n")
  cat("2. 检查目录是否包含完整的app.R文件\n")
  cat("3. 检查网络连接是否正常\n")
  cat("4. 如果应用名已存在，请修改appName参数\n")
})
