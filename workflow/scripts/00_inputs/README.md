# scripts/00_inputs

Scripts for module 00_inputs. Each script: starts with cleo_log, fails only via cleo_fail(code), never writes outside its declared outputs/log.

- `check_raw_inputs.py`: entry_point raw input checks (E101-E103).
- `h5mu_qc_entry.py`: entry_point h5mu_qc, step `check` (rule input_check_h5mu_qc) and step `split` (rule prep_split_h5mu_qc).
