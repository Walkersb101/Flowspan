# Flowspan CI on Rocinante

GitHub Actions splits CI across GitHub-hosted Ubuntu runners and the
self-hosted runner labeled `flowspan-ci` on Rocinante:

- **GitHub-hosted `ubuntu-24.04` (parallel):** `format`, `headless-debug`,
  `headless-release`, `sanitizers`, and manual/weekly `numerical-acceptance`,
  plus all jobs for pull requests and feature branches.
- **Rocinante (`flowspan-ci`, up to 6 build/test workers):** `integration`
  (MPI + viewer Release) and `coverage` (MPI + viewer Debug + gcovr) on pushes
  to `main`, taking advantage of its pre-installed MPI/X11 toolchain and 4 GB
  persistent ccache volume. CI still runs the tests and collects fresh coverage
  on every push.

The Compose app lives under `/home/sam/Docker/FlowspanCI`. Its image extends
GitHub's official Linux runner with the Flowspan toolchain, MPI, and viewer
dependencies. Jobs run inside the container as the non-root runner user.
The container connects outbound to GitHub and publishes no ports. It has no
host bind mounts or Docker socket.

## Operate the runner

From the app directory, check it with `docker compose ps` and
`docker compose logs --tail 30 runner`. Check cache usage with
`docker compose exec runner ccache --show-stats`. GitHub lists it under
**Settings → Actions → Runners**. Use `docker compose restart runner` to restart
the existing container.

The GitHub registration and runner workspace live in the container's writable
layer. When replacing the container, register the replacement with a fresh
repository registration token. Keep tokens and runner credentials out of the
repository. The registration command, run as the container user in
`/home/runner`, is:

```sh
./config.sh --unattended --url https://github.com/Walkersb101/Flowspan \
    --token "$RUNNER_REGISTRATION_TOKEN" --name rocinante-flowspan \
    --labels flowspan-ci --work _work --replace
```
