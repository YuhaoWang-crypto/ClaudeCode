from http.server import *
class H(BaseHTTPRequestHandler):
    def do_POST(s):
        b=s.rfile.read(int(s.headers.get('content-length',0))); print(s.path,b[:200],flush=True)
        s.send_response(202); s.end_headers(); s.wfile.write(b'{}')
    do_GET=do_POST
HTTPServer(('127.0.0.1',6000),H).serve_forever()
