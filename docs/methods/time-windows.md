# Time windows

The headless runner uses a fixed-duration window with a local step limit.
The coupled-window helper stages copies of both participant states, performs
one explicit exchange at the beginning, and publishes the two trial states
only if exchange and both local advances accept. Participants define their own
step limits and exchange quantities. Callbacks may mutate trial state only
and the helper relies on independent copy semantics. The analytic impulse
test uses a lumped body and a collection of parcels with different local step
limits. It checks momentum conservation and rollback. The copy-based prototype
is intended for small states. The split tank uses its own iterative pressure exchange.
