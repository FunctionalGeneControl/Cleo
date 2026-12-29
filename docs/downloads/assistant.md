# Use Cleo with an AI assistant

AI assistants such as Claude, ChatGPT or Gemini can help you set up and run Cleo, and explain an error, when you give
them Cleo's **assistant pack**. The pack is generated from the code and the documentation of this version
(`tools/build_assistant_pack.py`), so it lists exactly the config keys, rules, outputs and error codes that exist.

## The files

| file | what |
|---|---|
| `CLEO_ASSISTANT_MANUAL.md` | every error and warning code (meaning, where it is raised, how to check, fix), every config key (default, allowed values, effect), every rule (inputs, outputs, environment), every output file and column, the methods with equations, troubleshooting decision trees and worked questions |
| `ASSISTANT_INSTRUCTIONS.md` | the instructions to give the assistant: ask for the error code and the log, never invent parameters, cite the documentation, point to the demo |
| `llms-full.txt` | every page of this site as one text file |
| `README_claude_project.md`, `README_custom_gpt.md`, `README_gemini_gem.md` | setup notes per platform |

Download: [assistant pack folder](https://functionalgenecontrol.github.io/Cleo/downloads/assistant/) of the site, or
`dist/assistant/` of the repository. The site also serves [llms.txt](../llms.txt) and [llms-full.txt](../llms-full.txt)
(the [llms.txt convention](https://llmstxt.org/): a summary of the site and links to every page).

## Set it up

1. Create a project / custom assistant on your platform (see the README of that platform in the pack).
2. Paste `ASSISTANT_INSTRUCTIONS.md` as its instructions; upload `CLEO_ASSISTANT_MANUAL.md` and `llms-full.txt` as
   its files.
3. Check the platform's current limits on the number and size of uploaded files: they change over time. If the pack
   does not fit, make a split copy (at most N files of at most M MB each):

    ```bash
    python tools/build_assistant_pack.py --split split_pack --max-files N --max-mb M
    ```

4. Ask it about your run: paste the whole `[CLEO-E...]` message and the end of the rule's log.

An assistant can still be wrong: check its answer against the page it cites. Use the pack of the Cleo version you run.
