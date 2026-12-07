# Security policy

## Reporting a problem

Please do not open a public issue for a security problem (for example a leaked credential, a path
traversal when reading a user's file, or code that runs untrusted input).

Use GitHub's private reporting: open the repository's **Security** tab and choose **Report a
vulnerability**. We read reports within a week and tell you what we plan to do.

## What is in scope

- The `grnbench` Python package and its command line, including the plugin loader and the
  interface (`grnbench ui`).
- The release files in this repository.

## What is not

- The data sets and reference networks we link to (report those to their owners).
- Results of the benchmark itself: a wrong score is a bug, not a vulnerability; use a normal issue.

## Supported versions

Only the latest release receives fixes.
