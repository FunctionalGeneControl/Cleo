"""MkDocs hooks (mkdocs.yml `hooks:`): HTML comments of the Markdown sources are not published in the site."""
import re

_COMMENT = re.compile(r"<!--.*?-->\n?", re.S)


def on_page_markdown(markdown, **kwargs):
    return _COMMENT.sub("", markdown)
