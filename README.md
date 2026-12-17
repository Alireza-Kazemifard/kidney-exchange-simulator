# Kidney Exchange Simulator (TTCC)

A Python simulator of the Top Trading Cycles and Chains (TTCC) mechanism for kidney paired donation, based on Roth, Sönmez and Ünver (2004). The project explores cycle and chain allocation, simplified donor–recipient compatibility and alternative chain selection policies, including a custom score-based rule.

**Author:** Alireza Kazemifard · [نسخه فارسی](README_FA.md)

## Features

- ABO compatibility and simplified virtual crossmatch using unacceptable HLA antigens.
- Preference ranking with a utility function based on donor age and HLA mismatch.
- Cycle and waitlist-chain processing with configurable length limits.
- Seven chain-selection policies (a–g), including a score-based policy for hard-to-match groups.
- Interactive command-line interface, JSON state persistence and graph visualization.

## Installation and execution

Python 3.12 or newer is recommended.

```bash
git clone https://github.com/Alireza-Kazemifard/kidney-exchange-simulator.git
cd kidney-exchange-simulator
python -m pip install -r requirements.txt
python kidney.py
```

To try the included 60-pair example, choose menu option **6** (Load State), enter `sample.json`, choose **2** (Generate All Preferences), then **4** (Run TTCC Algorithm). Enter the cycle and chain length limits or leave them blank, and select a rule (`a`–`g`). Option **8** loads the built-in 12-pair example instead. Use option **0** to exit.

## Mechanism

Patients point to their preferred available donor kidney or the waitlist. Kidneys point to their paired patients. Directed cycles are processed before eligible waitlist chains. Chain policies determine which chain is selected and whether its participants remain active or are removed.

| Rule | Selection policy |
|---|---|
| a | Shortest chain; remove |
| b | Longest chain; remove |
| c | Longest chain; keep |
| d | Patient priority; remove |
| e | Patient priority; keep |
| f | Patient priority; remove if the initiating pair's donor is type O, otherwise keep |
| g | Highest weighted score; keep (subject to final-transaction handling) |

### Score-based chain selection (Rule g)

The custom heuristic scores each eligible chain by assigning 10 points per patient, 5 additional points per type O patient and 10 additional points per patient with PRA ≥ 80. The highest-scoring candidate is selected. These weights express a preference for longer chains and hard-to-match patients; they do not establish a proven improvement in fairness or efficiency.

## Example visualization

![Initial exchange graph](graph_initial_state.png)

The included images illustrate initial, post-cycle and final states. Running the simulator writes graph images to the current working directory and prints counts of simulated exchange assignments, waitlist assignments and pairs with no exchange. The figures are illustrative outputs, not clinical results.

## Scope and limitations

The compatibility and utility models are simplified for simulation. They do not replace clinical testing or transplant allocation procedures. Rule g is an experimental heuristic; its relative performance and fairness require controlled benchmarking. The simulator is an academic implementation, not a clinical decision-support system.

## Repository structure

```text
kidney.py                  Simulator and CLI
sample.json                Example pool of 60 patient–donor pairs
graph_initial_state.png    Example initial graph
graph_post_cycles_state.png
graph_final_state.png
requirements.txt           Visualization dependencies
README_FA.md                Persian documentation
LICENSE                     MIT License
```

## Reference

Roth, A. E., Sönmez, T., & Ünver, M. U. (2004). Kidney exchange. *The Quarterly Journal of Economics*, 119(2), 457–488.

## License

[MIT License](LICENSE).
