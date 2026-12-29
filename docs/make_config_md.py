"""Write docs/CONFIG.md from the config schema and the default config.

Run from the repository root:  python docs/make_config_md.py
For every key of workflow/schemas/config.schema.yaml: its default in config/config.yaml, the allowed values from the
schema (type / enum / range) and the schema's description (or, when the schema has none, the comment next to the key
in config/config.yaml).
"""
import json
import os
import re

import yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCHEMA = os.path.join(ROOT, "workflow", "schemas", "config.schema.yaml")
CONFIG = os.path.join(ROOT, "config", "config.yaml")
OUT = os.path.join(ROOT, "docs", "CONFIG.md")


def md_text(text):
    """Escape < and > outside `code` spans, so that placeholders such as <sample> show as text (not as HTML tags)."""
    parts = re.split(r"(`+[^`]*`+)", text)
    return "".join(p if p.startswith("`") else p.replace("<", "&lt;").replace(">", "&gt;") for p in parts)


def comments(path):
    """{dotted key: inline comment} from the default config (indentation gives the nesting)."""
    out, stack = {}, []
    for line in open(path):
        m = re.match(r"^( *)([A-Za-z_][A-Za-z0-9_]*):(.*)$", line.rstrip("\n"))
        if not m:
            continue
        ind = len(m.group(1)) // 2
        stack = stack[:ind] + [m.group(2)]
        rest = m.group(3)
        c = rest.split("#", 1)[1].strip() if "#" in rest and not rest.strip().startswith(("'", '"')) else ""
        out[".".join(stack)] = c
    return out


def clean(text):
    return md_text(text.replace("|", "\\|").strip())


def allowed(node):
    if "enum" in node:
        return " \\| ".join(f"`{v}`" for v in node["enum"])
    for k in ("oneOf", "anyOf"):
        if k in node:
            return " or ".join(allowed(x) or str(x.get("type", "")) for x in node[k])
    t = node.get("type", "")
    t = " or ".join(t) if isinstance(t, list) else t
    rng = []
    for k, s in (("minimum", ">="), ("exclusiveMinimum", ">"), ("maximum", "<="), ("exclusiveMaximum", "<")):
        if k in node:
            rng.append(f"{s} {node[k]}")
    return t + (f" ({', '.join(rng)})" if rng else "")


def fmt(v):
    if v is None:
        return "`null`"
    if isinstance(v, (dict, list)):
        return "`" + json.dumps(v) + "`"
    if isinstance(v, bool):
        return f"`{str(v).lower()}`"
    return f"`{v}`"


def main():
    schema = yaml.safe_load(open(SCHEMA))
    cfg = yaml.safe_load(open(CONFIG))
    com = comments(CONFIG)
    lines = ["# Configuration keys", "",
             "Every key of `config/config.yaml`. The config is validated against `workflow/schemas/config.schema.yaml`",
             "before any rule runs: unknown keys are rejected and a missing required key stops the run. Defaults below are",
             "the values in `config/config.yaml`. A few blocks also have schema defaults (they are filled in when a block or",
             "key is missing): `run_summary`, `metacell_fragments`, `prior.seed_sensitivity` and some keys marked in the schema.",
             "",
             "This page is written by `python docs/make_config_md.py` from the schema descriptions (or the comment next to",
             "the key in `config/config.yaml` when the schema has none).", ""]

    def walk(node, path, c, depth):
        for k, v in node.get("properties", {}).items():
            p = path + [k]
            key = ".".join(p)
            val = c.get(k, None) if isinstance(c, dict) else None
            present = isinstance(c, dict) and k in c
            desc = clean(v.get("description", "") or com.get(key, ""))
            if "properties" in v:
                if depth == 0:
                    lines.extend(["", f"## `{key}`", ""])
                    if desc:
                        lines.extend([desc, ""])
                    lines.extend(["| key | default | allowed | description |", "|---|---|---|---|"])
                else:
                    lines.append(f"| `{key}` | (block) | | {desc} |")
                walk(v, p, val if isinstance(val, dict) else {}, depth + 1)
            else:
                if depth == 0:
                    lines.extend(["", f"## `{key}`", "", "| key | default | allowed | description |", "|---|---|---|---|"])
                default = fmt(val) if present else "(not in the default config)"
                lines.append(f"| `{key}` | {default} | {md_text(allowed(v))} | {desc} |")

    walk(schema, [], cfg, 0)
    open(OUT, "w").write("\n".join(lines).rstrip() + "\n")
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
