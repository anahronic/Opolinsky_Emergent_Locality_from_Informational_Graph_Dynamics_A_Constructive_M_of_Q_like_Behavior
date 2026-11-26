# Audited agent package (kept unchanged)

`TIV_5_2_RESEARCH_VALIDATION_FINAL.zip` is the validation package that an AI agent produced from the technical assignment "TIV 5.2 Research Validation". The archive includes that assignment (`sources/original/MASTER_TECHNICAL_ASSIGNMENT.txt`).

- SHA-256: `f42789fb3e830060f1cf28d2bbb7ff6c6387633cab1dc697af73e63558eb2618`
- It is stored byte-for-byte as received, so that every defect listed in [`../RED_TEAM_AUDIT_RU.md`](../RED_TEAM_AUDIT_RU.md) can be checked against the original. `../code/reproduce_agent_forecast_bugs.py` needs an extracted copy of it.

**Status:** only the spectral analysis (gate G1) was confirmed. The Boltzmann, competitor, UV–IR and reproducibility claims (G3, G4, G6, G7) do not hold as stated. The physical-model gate G2 reaches the right verdict for the wrong reasons. See §0 and §2 of the audit. Do not quote numbers from this archive without checking them against the audit.
