# Use the Cleo assistant pack with ChatGPT

AI assistants such as Claude, ChatGPT or Gemini can answer questions about Cleo when you give them this pack. These
notes describe a custom GPT; the steps of the other platforms are in the other README files of this folder.

1. Create a custom GPT.
2. Paste the content of `ASSISTANT_INSTRUCTIONS.md` as its instructions.
3. Upload `CLEO_ASSISTANT_MANUAL.md` and `llms-full.txt` as its knowledge files.
4. Check the platform's current limits on the number and size of files before you upload: they change over time. If
   the files are too many or too large, make a split copy of the pack:
   `python tools/build_assistant_pack.py --split split_pack --max-files N --max-mb M`
   (N files of at most M MB each; set N and M to the platform's limits) and upload the files of `split_pack/`.
5. Test it with a question from section 7 of the manual, e.g. "My run stopped with [CLEO-E010]. What now?".

The pack is generated from the code of the same Cleo version; use the pack of the version you run (it is published
with the documentation site and kept in `dist/assistant/` of the repository).
