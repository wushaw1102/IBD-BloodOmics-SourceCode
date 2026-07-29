@echo off
title IBD外周血数据分析平台
chcp 65001 >nul

echo ============================================================
echo IBD外周血数据分析平台 - 启动器
echo ============================================================
echo.

REM 检查R
where Rscript >nul 2>&1
if %ERRORLEVEL% NEQ 0 (
    echo 错误: 未找到Rscript
    echo 请确保R已安装并添加到PATH
    pause
    exit /b 1
)

echo 1. 启动Shiny分析平台 (推荐)
echo 2. 打开HTML报告
echo 3. 运行数据处理脚本
echo.

set /p choice="请选择 (1/2/3): "

if "%choice%"=="1" (
    echo.
    echo 正在启动Shiny平台...
    echo 启动后请在浏览器中打开: http://127.0.0.1:3838
    echo 按Ctrl+C停止服务器
    echo.
    Rscript -e "shiny::runApp('C:/7.22_GEO_IBD/app.R', port=3838, launch.browser=TRUE)"
) else if "%choice%"=="2" (
    echo.
    echo 正在生成HTML报告...
    Rscript -e "rmarkdown::render('C:/7.22_GEO_IBD/report.Rmd', output_file='C:/7.22_GEO_IBD/report.html')"
    start C:/7.22_GEO_IBD/report.html
) else if "%choice%"=="3" (
    echo.
    echo 正在运行数据处理脚本...
    Rscript "C:/7.22_GEO_IBD/master_process.R"
) else (
    echo 无效选择
)

pause