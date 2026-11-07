# Security policy

Twindex is a verifier, so a **soundness bug** (any input that makes the checker
report VALID for a claim that is false) is treated as a security issue.

## Reporting

Please report soundness bugs and other vulnerabilities privately through
[GitHub private vulnerability reporting](https://github.com/Arnav-M10/Twindex/security/advisories/new).
Include a certificate or a Python snippet that reproduces the problem. Do not
open a public issue for a soundness bug before a fix is released.

Expect an acknowledgement within a week. Fixes ship with a regression test and
a changelog entry.

## Supported versions

| version | supported |
|---------|-----------|
| 0.1.x   | yes       |
