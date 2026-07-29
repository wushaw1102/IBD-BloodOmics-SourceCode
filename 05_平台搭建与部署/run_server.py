import http.server, socketserver, os, sys, threading, webbrowser, time, json

# 设置工作目录
DEPLOY_DIR = r'C:\7.22_GEO_IBD\搭建在线平台'
DATA_DIR = r'C:\7.22_GEO_IBD'
PORT = 8081

class QuietHandler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=DEPLOY_DIR, **kwargs)
    
    def log_message(self, format, *args):
        pass  # Suppress all logging for cleaner output
    
    def do_GET(self):
        # Handle file downloads from GSE directories
        if self.path.startswith('/files/'):
            # Parse path: /files/GSE100833/GSE100833_sample_info.xlsx
            parts = self.path.split('/', 3)
            if len(parts) >= 4:
                gse = parts[2]
                filename = parts[3]
                filepath = os.path.join(DATA_DIR, gse, filename)
                if os.path.exists(filepath):
                    self.send_response(200)
                    self.send_header('Content-Type', 'application/octet-stream')
                    self.send_header('Content-Disposition', f'attachment; filename="{filename}"')
                    self.end_headers()
                    with open(filepath, 'rb') as f:
                        self.wfile.write(f.read())
                    return
        super().do_GET()

def start_server():
    socketserver.TCPServer.allow_reuse_address = True
    with socketserver.TCPServer(('127.0.0.1', PORT), QuietHandler) as httpd:
        print("=" * 60)
        print("  IBD-BloodAtlas 服务器已启动")
        print("=" * 60)
        print(f"  本机访问: http://127.0.0.1:{PORT}")
        print(f"  网页文件: http://127.0.0.1:{PORT}/index.html")
        print(f"  数据目录: {DATA_DIR}")
        print("=" * 60)
        print("  按 Ctrl+C 停止服务")
        print()
        sys.stdout.flush()
        httpd.serve_forever()

if __name__ == '__main__':
    # 自动在浏览器中打开
    t = threading.Thread(
        target=lambda: (time.sleep(1.5), webbrowser.open(f'http://127.0.0.1:{PORT}')),
        daemon=True
    )
    t.start()
    start_server()
