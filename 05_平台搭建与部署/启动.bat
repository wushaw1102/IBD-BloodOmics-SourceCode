@echo off
chcp 65001 >nul
cd /d "C:\7.22_GEO_IBD\搭建在线平台"
echo ========================================
echo   IBD-BloodAtlas 启动中...
echo ========================================
python run_server.py
pause
