# 🚀 IBD-BloodOmics 部署到 shinyapps.io - 完整指南

## 📋 准备工作

在开始之前，请确保您已准备以下内容：

1. **Shiny应用文件**：`app.R` (位于 `C:\7.22_GEO_IBD\搭建在线平台\`)
2. **Shiny Cloud账号**：[https://www.shinyapps.io/](https://www.shinyapps.io/)（免费额度可用）
3. **R和必要的包**：`shiny`, `rsconnect`, `DT`, `ggplot2`, `reshape2`, `scales`, `grepel`, `jsonlite`, `openxlsx`
4. **网络连接**：能访问互联网的电脑

---

## 🔑 第一步：安装并加载 R 包

```r
# 首次运行时执行
install.packages(c("shiny", "rsconnect"))
```

---

## 🔐 第二步：设置认证信息（一次性）

> ⚠️ **安全提示**：以下代码中的 token 包含敏感信息。请勿将含有此token的脚本公开分享或上传到公共仓库。
> 
> 更安全的方式是将token保存在 `.Renviron` 文件中，而非硬编码在脚本里。

```r
library(rsconnect)

# 设置您的账号信息
rsconnect::setAccountInfo(
  name = 'ibdbioinfo',
  token = '0E84BAE7392CE7C09D0DD2D1E48FA9A1',
  secret = 'o9mKv5252U/0GPH7byppNO58LSfHUJdN3p4Mte7j'
)

# 验证连接是否成功
rsconnect::deployApp(appDir = ".", appName = "test-deploy", forced = TRUE)
```

运行后应该会返回部署成功的消息和一个URL（如 `https://ibdbioinfo.shinyapps.io/test-deploy/`）。您可以先删除这个测试部署：

```r
rsconnect::removeApp(appName = "test-deploy")
```

---

## 📦 第三步：主部署命令

```r
library(rsconnect)

# 部署IBD-BloodOmics Shiny应用
rsconnect::deployApp(
  appDir = "C:/7.22_GEO_IBD/搭建在线平台/",
  appName = "IBD-BloodOmics",   # 应用名，需全局唯一
  server = "https://www.shinyapps.io"  # 默认值，可选
)
```

### 💡 常见报错及解决方案

| 错误信息 | 可能原因 | 解决方法 |
|----------|---------|---------|
| `Error: Application name already in use` | 应用名已存在 | 修改 `appName`，如 `IBD-BloodOmics-2` |
| `Error: Could not find specified directory` | 路径错误 | 检查文件夹是否存在且包含 `app.R` |
| `Error: missing required package xxx` | 缺少依赖包 | 先安装缺失的包：`install.packages("xxx")` |
| `HTTP 401 Unauthorized` | Token/Secret无效 | 重新检查 `setAccountInfo()` 是否正确 |

---

## 🖥️ 第四步：查看部署结果

部署成功后，控制台会输出一个类似以下的URL：

```
Deployed successfully to https://ibdbioinfo.shinyapps.io/IBD-BloodOmics/
```

您可以通过以下方式访问：
- **手机浏览器**：输入上面显示的URL
- **其他设备**：任何人都可以通过该链接访问

---

## 📱 在手机上的访问方式

### 场景 1：与同一WiFi下的电脑连接
1. 手机连接到和电脑相同的Wi-Fi网络
2. 查看电脑本地IP地址（Windows：`ipconfig` → IPv4 地址）
3. 在手机浏览器输入：`http://[电脑IP]:8081` （本地服务器版本）或公网URL（部署后）

### 场景 2：不同网络（手机4G/5G，电脑WiFi）
1. 必须先将应用部署到 shinyapps.io（上述步骤）
2. 获取公网URL（如 `https://ibdbioinfo.shinyapps.io/IBD-BloodOmics/`）
3. 手机浏览器直接打开该URL

---

## ⏸️ 日常管理命令

```r
# 查看所有已部署的应用
rsconnect::listApps()

# 停止某个应用（节省免费额度）
rsconnect::stopApp(appName = "IBD-BloodOmics")

# 重新启动应用
rsconnect::startApp(appName = "IBD-BloodOmics")

# 更新已有应用（代码改动后重新部署）
rsconnect::updateApp(appName = "IBD-BloodOmics", 
                     appDir = "C:/7.22_GEO_IBD/搭建在线平台/")

# 删除应用
rsconnect::removeApp(appName = "IBD-BloodOmics")
```

---

## 📂 app.R 完整内容备份（供参考）

如果您需要备份或查看完整的 Shiny 代码：

```r
library(shiny)
library(shinydashboard)
library(DT)
library(ggplot2)
library(reshape2)
library(scales)
library(ggrepel)
library(jsonlite)
library(openxlsx)

# ... [完整代码同前] ...

ui <- dashboardPage(...)
server <- function(input, output, session) { ... }
shinyApp(ui, server)
```

---

## 🎯 部署完成后的下一步

1. ✅ **用手机打开部署的URL**，确认一切正常工作
2. ✅ **分享给合作者**，获取反馈
3. ✅ **如有需要**，考虑升级付费套餐以获得更多小时数和带宽
4. ✅ **定期备份**您的本地 `index.html` 和 `metadata_index.json`

---

## 🔒 安全注意事项

⚠️ **关于您的token的安全提醒：**

1. **不要把含有token的脚本上传到GitHub等公共代码仓库**
2. **不要随意分享给他人**，特别是如果这些人是不可信的
3. **一旦怀疑泄露，请立即通过shinyapps.io账户面板重置token**
4. **生产环境建议**使用更安全的认证方式（如API key、OAuth2等）

---

祝您部署顺利！如果遇到问题，可以随时回来继续提问。🚀
