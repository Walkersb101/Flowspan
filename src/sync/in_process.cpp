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
        link.ready.wait(lock, [&] { return link.failure || !send; });
        if (link.failure) std::rethrow_exception(link.failure);
        send.emplace(Rendezvous::Message{stage, {outgoing.begin(), outgoing.end()}});
        link.ready.notify_all();
        link.ready.wait(lock, [&] { return link.failure || receive.has_value(); });
        if (link.failure) std::rethrow_exception(link.failure);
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
    std::jthread right([&] {
        InProcessExchange exchange(link, 1);
        try {
            right_endpoint(exchange);
        } catch (...) {
            link.cancel(std::current_exception());
        }
    });
    InProcessExchange exchange(link, 0);
    try {
        left_endpoint(exchange);
    } catch (...) {
        link.cancel(std::current_exception());
    }
    right.join();
    if (link.failure) std::rethrow_exception(link.failure);
}

} // namespace sim::sync
