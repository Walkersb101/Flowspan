#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace sim {

struct TimeWindow {
    double duration_seconds;
};

// Equal local steps cover the window with no leftover step from repeated subtraction.
// The callback may reject a step. This function by itself does not own the state.
template <class Step>
bool advance_window(TimeWindow window, double max_step_seconds, Step step) {
    if (!std::isfinite(window.duration_seconds) || window.duration_seconds < 0 ||
        !std::isfinite(max_step_seconds) || max_step_seconds <= 0)
        throw std::invalid_argument("Invalid time window or step limit");
    if (window.duration_seconds == 0) return true;

    const double count = std::max(1.0, std::ceil(window.duration_seconds / max_step_seconds));
    if (!(count >= 1 && count < double(SIZE_MAX)))
        throw std::length_error("Too many local steps");
    const double dt = window.duration_seconds / count;
    if (dt == 0) throw std::length_error("Local step underflow");
    for (std::size_t i = 0; i < static_cast<std::size_t>(count); ++i)
        if (!step(dt)) return false;
    return true;
}

// Exchange runs once at the start of the window, on the trial states. Local
// advances have no access to the other participant. Callbacks must keep all
// changes in their trial arguments so rejection or an exception can discard them.
template <class First, class Second, class Exchange, class AdvanceFirst, class AdvanceSecond>
    requires (std::is_nothrow_swappable_v<First> && std::is_nothrow_swappable_v<Second>)
bool advance_coupled_window(TimeWindow window, First &first, Second &second,
                            Exchange exchange, AdvanceFirst advance_first,
                            AdvanceSecond advance_second) {
    if (!std::isfinite(window.duration_seconds) || window.duration_seconds <= 0)
        throw std::invalid_argument("Coupling requires a positive finite duration");
    if constexpr (std::is_same_v<First, Second>)
        if (&first == &second) throw std::invalid_argument("Coupling requires distinct states");
    auto first_trial = first;
    auto second_trial = second;
    if (!exchange(window, first_trial, second_trial) ||
        !advance_first(window, first_trial) || !advance_second(window, second_trial))
        return false;

    using std::swap;
    swap(first, first_trial);
    swap(second, second_trial);
    return true;
}

// Owns an accepted boundary and commits the clock, participants and history
// together. Participants and history must copy their mutable data independently.
// The driver is synchronous. Publish external output from accepted() after
// advance() returns true, and reacquire references after each successful advance.
template <class First, class Second, class ExchangeHistory>
class CoupledWindows {
public:
    struct State {
        First first;
        Second second;
        ExchangeHistory exchange_history;
        double time_seconds = 0;
    };

    explicit CoupledWindows(State initial)
        : current(std::make_unique<State>(std::move(initial))) {
        if (!std::isfinite(current->time_seconds) || current->time_seconds < 0)
            throw std::invalid_argument("Invalid initial coupling time");
    }

    const State &accepted() const { return *current; }

    template <class Exchange, class AdvanceFirst, class AdvanceSecond, class Accept>
    bool advance(TimeWindow window, Exchange exchange, AdvanceFirst advance_first,
                 AdvanceSecond advance_second, Accept accept) {
        const double start = current->time_seconds;
        const double end = start + window.duration_seconds;
        if (!(end > start) || !std::isfinite(end))
            throw std::invalid_argument("Coupling window must advance the finite clock");

        // Copy the complete boundary, including solver caches. A rejection or
        // exception leaves the original state alive at the same address.
        auto trial = std::make_unique<State>(*current);
        if (!exchange(window, start, trial->first, trial->second, trial->exchange_history) ||
            !advance_first(window, trial->first) || !advance_second(window, trial->second))
            return false;
        trial->time_seconds = end;
        if (!accept(std::as_const(*trial))) return false;

        current.swap(trial);
        return true;
    }

private:
    std::unique_ptr<State> current;
};

} // namespace sim
