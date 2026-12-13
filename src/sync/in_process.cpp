#include "sync/in_process.hpp"

#include <array>
#include <condition_variable>
#include <exception>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>

namespace sim::sync {

namespace {

struct Rendezvous {
    struct Message { Stage stage; std::vector<std::byte> bytes; };
    std::mutex mutex;
    std::condition_variable ready;
    std::array<std::optional<Message>, 2> mailbox;
    std::exception_ptr failure;
    bool endpoint_finished = false;

    void finish() {
        const std::lock_guard lock(mutex);
        endpoint_finished = true;
        ready.notify_all();
    }

    void cancel(std::exception_ptr error) {
        const std::lock_guard lock(mutex);
        if (!failure) failure = error;
        ready.notify_all();
    }
};

class InProcessExchange final : public Exchange {
public:
    InProcessExchange(Rendezvous &link, int side) : link(link), side(side) {}

    void swap(Stage stage, std::span<const std::byte> outgoing,
              std::vector<std::byte> &incoming) override {
        std::unique_lock lock(link.mutex);
        auto &send = link.mailbox[side];
        auto &receive = link.mailbox[1 - side];
        link.ready.wait(lock, [&] { return link.failure || link.endpoint_finished || !send; });
        if (link.failure) std::rethrow_exception(link.failure);
        send.emplace(Rendezvous::Message{stage, {outgoing.begin(), outgoing.end()}});
        link.ready.notify_all();
        link.ready.wait(lock, [&] { return link.failure || link.endpoint_finished || receive.has_value(); });
        if (link.failure) std::rethrow_exception(link.failure);
        // The peer may have returned after posting its final message.
        if (!receive) throw std::runtime_error("Peer returned before completing the exchange");
        if (receive->stage != stage)
            throw std::runtime_error("Local split endpoints disagree on exchange stage");
        incoming = std::move(receive->bytes);
        receive.reset();
        link.ready.notify_all();
    }

private:
    Rendezvous &link;
    int side;
};

} // namespace

void run_in_process(const std::function<void(Exchange &)> &left_endpoint,
                    const std::function<void(Exchange &)> &right_endpoint) {
    Rendezvous link;
    const auto run = [&](int side, const std::function<void(Exchange &)> &endpoint) {
        InProcessExchange exchange(link, side);
        try {
            endpoint(exchange);
            link.finish();
        } catch (...) {
            link.cancel(std::current_exception());
        }
    };
    std::jthread right(run, 1, std::cref(right_endpoint));
    run(0, left_endpoint);
    right.join();
    if (link.failure) std::rethrow_exception(link.failure);
}

} // namespace sim::sync
