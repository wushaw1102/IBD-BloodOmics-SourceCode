import http.server, socketserver, os, sys

DEPLOY_DIR = r'C:\7.22_GEO_IBD\搭建在线平台'
DATA_DIR = r'C:\7.22_GEO_IBD'
PORT = 8081

class QuietHandler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=DEPLOY_DIR, **kwargs)
    
    def log_message(self, format, *args):
        pass
    
    def do_GET(self):
        if self.path.startswith('/files/'):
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

if __name__ == '__main__':
    socketserver.TCPServer.allow_reuse_address = True
    with socketserver.TCPServer(('127.0.0.1', PORT), QuietHandler) as httpd:
        print('=' * 60)
        print('  IBD-BloodAtlas Server Started')
        print('=' * 60)
        print(f'  Access: http://127.0.0.1:{PORT}')
        print(f'  Data: {DATA_DIR}')
        print('=' * 60)
        sys.stdout.flush()
        httpd.serve_forever()
