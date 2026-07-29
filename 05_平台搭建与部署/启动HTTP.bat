@echo off
chcp 65001 >nul
cd /d "%~dp0"
echo ========================================
echo   IBD-BloodAtlas HTTP 服务器
echo ========================================
echo.
echo 正在启动服务器...
echo 访问地址: http://127.0.0.1:8080
echo 按 Ctrl+C 停止
echo.
python -m http.server 8080
pause
