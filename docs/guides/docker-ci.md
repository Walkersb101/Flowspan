# Flowspan CI on Rocinante

GitHub Actions sends the CPU test and coverage jobs for pushes to `main` to the
runner labeled `flowspan-ci`. Formatting and all jobs for pull requests, other
branch pushes, and manual runs use GitHub-hosted Ubuntu. Rocinante runs one job
at a time with four build and test workers. Its persistent Docker volume has a
4 GB ccache for C and C++ compiler output. CI still runs the tests and collects
fresh coverage on every push.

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
