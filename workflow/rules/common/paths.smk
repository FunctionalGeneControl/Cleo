# ═══════════════════════════════════════════════════════════════════════════
#  COMMON — output layout (see CONVENTIONS.md §3)
#      <output_dir>/results/<NN_module>/<level>/<id>/<file>
#      <output_dir>/logs/<NN_module>/<level>/<id>/<rule>.log      (mirrors results)
#      <output_dir>/benchmarks/<NN_module>/<level>/<id>/<rule>.tsv
#  level = global | sample/{sample} | group/{group}
#  Logs and benchmarks NEVER go into the code folder.
# ═══════════════════════════════════════════════════════════════════════════

OUTPUT_DIR = config["output_dir"]


def RES(rel: str) -> str:
    return os.path.join(OUTPUT_DIR, "results", rel)


def LOG(rel: str) -> str:
    return os.path.join(OUTPUT_DIR, "logs", rel)


def BENCH(rel: str) -> str:
    return os.path.join(OUTPUT_DIR, "benchmarks", rel)


# Stub action shared by every rule that is not ported yet. Real rules replace it with script:/shell:.
# a stub used to `touch {output}`, i.e. make EMPTY files that later looked finished (with
# rerun-triggers mtime nothing would ever redo them). Now it writes CLEO-E014 (error_registry.yaml) to its log and to
# stderr and exits 1 WITHOUT creating any output; Snakemake then reports the job as failed.
def _stub_shell() -> str:
    import shlex

    e = CLEO_ERRORS["E014"]
    head = "\n".join([
        f"[CLEO-E014] {e['message']}",
        "  Detail : rule @RULE@ is a placeholder (not ported yet); it made nothing. Its outputs would be:",
    ])
    tail = "\n".join([f"  Fix    : {e['fix']}", "  Docs   : docs/ERRORS.md#e014"])
    # shlex.quote: one shell word; braces doubled so that only {rule} is filled in by Snakemake.
    q = lambda t: shlex.quote(t).replace("{", "{{").replace("}", "}}")
    head = q(head).replace("@RULE@", "{rule}")
    # outputs and log are passed QUOTED ({output:q}, {log:q}), as separate printf
    # arguments, so a ' or a space in a path can neither break the message nor make tee write a stray file.
    return (f"( printf '%s' {head}; printf ' %s' {{output:q}}; printf '\\n%s\\n' {q(tail)} ) "
            f"| tee {{log:q}} >&2; exit 1")


STUB = _stub_shell()
