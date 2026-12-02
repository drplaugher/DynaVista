# Security Policy

DynaVista is a scientific simulation library — it runs locally and does not
handle credentials, network services, or untrusted remote input, so security
risk is low. Even so, if you find a vulnerability (for example in how a rule
string or file is parsed, or in a dependency), please report it responsibly.

## Supported versions

| Version | Supported          |
|---------|--------------------|
| 0.7.x   | :white_check_mark: |
| < 0.7   | :x:                |

Security fixes are applied to the latest release.

## Reporting a vulnerability

Please **do not** open a public issue for a security problem. Report it privately
through GitHub instead:

1. Go to the repository's **Security** tab.
2. Click **Report a vulnerability** to open a private advisory.
3. Describe the issue and, if possible, a minimal way to reproduce it.

You can expect an acknowledgement within a few days. Once a fix is available it
will be released, and the report credited unless you prefer to remain anonymous.
