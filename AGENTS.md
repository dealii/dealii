# Agent guidance

deal.II is a finite element library written in C++ that uses CMake for building and CTest for testing.

- deal.II requires a human in the loop: commits and pull requests must be authored by humans who review, understand, and take responsibility for the changes; see the [AI contributions policy](CONTRIBUTING.md#ai-contributions).
- Read [CONTRIBUTING.md](CONTRIBUTING.md) for contribution requirements and coding conventions.
- Consult the [developer testsuite documentation](https://dealii.org/contribute/testsuite/) for building, running, and adding tests. See also [tests/README.md](tests/README.md).
- When finished with code changes, run `./contrib/utilities/indent` from the repository root. It applies clang-format and other formatting and checks, including license headers.
