#!/usr/bin/env python3
"""
SKAL Studio as a desktop window (no browser).

    pip install pywebview
    python skal/gui/skal_studio_app.py

Uses the system web view (WebKit on macOS, WebView2 on Windows, GTK/Qt WebKit on Linux) to show
skal_studio.html in its own application window. Files are opened with the normal file dialog.
"""
import os
import sys

try:
    import webview
except ImportError:
    sys.exit("pywebview is not installed: pip install pywebview")

HERE = os.path.dirname(os.path.abspath(__file__))
PAGE = os.path.join(HERE, "skal_studio.html")


def main():
    if not os.path.exists(PAGE):
        sys.exit(f"cannot find {PAGE}")
    html = open(PAGE, encoding="utf-8").read()
    # the published page is wrapped in a document skeleton at publish time; add one for the local window
    if "<html" not in html[:200].lower():
        html = ("<!doctype html><html><head><meta charset='utf-8'>"
                "<meta name='viewport' content='width=device-width,initial-scale=1'></head><body>"
                + html + "</body></html>")
    webview.create_window("SKAL Studio", html=html, width=1320, height=900, min_size=(900, 640))
    webview.start()


if __name__ == "__main__":
    main()
