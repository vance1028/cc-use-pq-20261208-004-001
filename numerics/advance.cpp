#include "numerics/transport.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace handoff {
namespace {

double slope(double a, double b, double c) {
    const auto left = b - a;
    const auto right = c - b;
    if (left > 0 && right > 0) {
        return std::min(left, right);
    }
    if (left < 0 && right < 0) {
        return std::max(left, right);
    }
    return 0;
}

class FlowOrder {
public:
    FlowOrder(std::size_t begin, std::size_t end, bool forward)
        : begin_(begin), end_(end), forward_(forward) {}

    std::size_t index(std::size_t order) const {
        return forward_ ? begin_ + order : end_ - 1 - order;
    }

    std::size_t size() const { return end_ - begin_; }

private:
    std::size_t begin_, end_;
    bool forward_;
};

void step_pipe(const Pipe& pipe, const FlowOrder order, const PipeFlux flux,
               double elapsed, const Field& before, Field& after) {
    if (flux.rate == 0) {
        for (std::size_t i = 0; i < order.size(); ++i) {
            const auto id = order.index(i);
            after[id] = before[id];
        }
        return;
    }
    const double coefficient = elapsed / pipe.cell_volume();
    double incoming = flux.entering;
    for (std::size_t position = 0; position < order.size(); ++position) {
        const auto id = order.index(position);
        const auto current = before[id];
        double outgoing = flux.rate * current;
        if (position > 0 && position + 1 < order.size()) {
            outgoing += 0.5 * flux.rate *
                        slope(before[order.index(position - 1)], current, before[order.index(position + 1)]);
        }
        if (position + 1 == order.size()) {
            outgoing = flux.leaving;
        }
        auto next = current + coefficient * (incoming - outgoing);
        if (!std::isfinite(next) || next < -64 * std::numeric_limits<double>::epsilon() * (1 + current)) {
            throw std::runtime_error("nonphysical concentration in " + pipe.name);
        }
        after[id] = std::max(0.0, next);
        incoming = outgoing;
    }
}

double average_entire_step(double first, double second, double dt) {
    return (first + second) * (0.5 * dt);
}

struct TankStageRates {
    long double incoming_mass{};  // mg/s entering the cylinder
    long double outgoing_mass{};  // mg/s leaving the cylinder
    Rate net_volume{};            // mL/s into the cylinder (signed)
};

std::string tank_label(const Plan& plan, std::size_t tank_id) {
    const auto& tank = plan.tanks[tank_id];
    return tank.name.empty() ? plan.nodes[tank.node].name : tank.name;
}

// Mass rates crossing a tank node during one routing evaluation. Pipe arrivals
// use the pipe's exit flux (its boundary cell value); pipe departures use the
// flux injected at the tank end (the mixed tank assay). Terminal rates follow
// the same partition as the ledger.
TankStageRates tank_stage_rates(const Plan& plan, const Period& period, std::size_t tank_id,
                                const Routing& routing) {
    const auto& tank = plan.tanks[tank_id];
    const auto node = tank.node;
    TankStageRates rates;
    rates.net_volume = node_net_rate(plan, period, node);
    for (std::size_t i = 0; i < plan.pipes.size(); ++i) {
        const auto q = period.pipe_flows[i];
        if (q == 0) {
            continue;
        }
        const auto& pipe = plan.pipes[i];
        if (pipe.from != node && pipe.to != node) {
            continue;  // segment unrelated to this cylinder node
        }
        const bool into = (q > 0 && pipe.to == node) || (q < 0 && pipe.from == node);
        if (into) {
            rates.incoming_mass += static_cast<long double>(routing.pipes[i].leaving);
        } else {
            rates.outgoing_mass += static_cast<long double>(routing.pipes[i].entering);
        }
    }
    for (std::size_t i = 0; i < plan.ports.size(); ++i) {
        const auto& port = plan.ports[i];
        if (port.node != node) {
            continue;
        }
        const auto& flow = period.port_flows[i];
        if (port.kind == PortKind::supply) {
            rates.incoming_mass += static_cast<long double>(litres_per_second(flow.rate)) *
                                   static_cast<long double>(flow.concentration);
        } else {
            rates.outgoing_mass += static_cast<long double>(routing.outlet_mass_rates[i]);
        }
    }
    return rates;
}

TankState euler_tank_predict(const Plan& plan, std::size_t tank_id,
                             const TankState& before, const TankStageRates& rates, double dt) {
    const long double seconds_dt = static_cast<long double>(dt);
    const long double volume0 = before.volume;
    const long double mass0 = volume0 * static_cast<long double>(before.concentration);
    const long double net_litres_per_second = static_cast<long double>(rates.net_volume) / 1000.0L;
    const long double volume1 = volume0 + net_litres_per_second * seconds_dt;
    const long double mass1 = mass0 + seconds_dt * (rates.incoming_mass - rates.outgoing_mass);
    long double assay1 = before.concentration;
    if (volume1 > 1e-18L) {
        assay1 = mass1 / volume1;
    }
    if (!std::isfinite(assay1) || !std::isfinite(volume1)) {
        throw std::runtime_error("nonphysical tank state in " + tank_label(plan, tank_id));
    }
    return {static_cast<double>(std::max(0.0L, volume1)), static_cast<double>(std::max(0.0L, assay1))};
}

}

Transport::Transport(const Plan& plan)
    : plan_(plan), stage_one_(plan.cell_count()), stage_two_(plan.cell_count()),
      tank_states_(plan.tanks.size()), tank_stage_one_(plan.tanks.size()) {
    integral_.port_volume.resize(plan.ports.size());
    integral_.port_mass.resize(plan.ports.size());
    integral_.pipe_in.resize(plan.pipes.size());
    integral_.pipe_out.resize(plan.pipes.size());
    for (std::size_t k = 0; k < plan.tanks.size(); ++k) {
        tank_states_[k] = {plan.tanks[k].initial_volume, plan.tanks[k].initial};
    }
}

void Transport::euler(const Period& period, Time elapsed, const Field& before,
                      Field& after, Routing& routing, const std::vector<TankState>* tank_states) {
    route(plan_, period, before, routing, tank_states);
    for (std::size_t i = 0; i < plan_.pipes.size(); ++i) {
        const FlowOrder order(plan_.offsets[i], plan_.offsets[i + 1], period.pipe_flows[i] >= 0);
        step_pipe(plan_.pipes[i], order, routing.pipes[i], seconds(elapsed), before, after);
    }
}

const FluxIntegral& Transport::advance(const Period& period, Time elapsed, Field& field) {
    if (field.size() != plan_.cell_count() || elapsed < 1 || elapsed > period.max_step) {
        throw std::logic_error("field size or step violates the compiled transport plan");
    }
    const double dt = seconds(elapsed);
    euler(period, elapsed, field, stage_one_, first_, &tank_states_);
    // First Euler prediction of every cylinder from the stage-one routing.
    for (std::size_t k = 0; k < plan_.tanks.size(); ++k) {
        const auto rates = tank_stage_rates(plan_, period, k, first_);
        tank_stage_one_[k] = euler_tank_predict(plan_, k, tank_states_[k], rates, dt);
    }
    euler(period, elapsed, stage_one_, stage_two_, second_, &tank_stage_one_);
    // Heun update of the cylinder inventory: mirror the pipe averaging
    // 0.5*(old + second Euler) for tracer mass. Volume follows the exact
    // constant-rate balance (the volume ODE is linear), which also matches the
    // volume transfers accumulated by the ledger.
    for (std::size_t k = 0; k < plan_.tanks.size(); ++k) {
        const auto rates1 = tank_stage_rates(plan_, period, k, first_);
        const auto rates2 = tank_stage_rates(plan_, period, k, second_);
        const long double h = static_cast<long double>(dt);
        const long double v0 = tank_states_[k].volume;
        const long double m0 = v0 * static_cast<long double>(tank_states_[k].concentration);
        const long double qnet = static_cast<long double>(rates1.net_volume) / 1000.0L;
        const long double v_new = v0 + qnet * h;
        const auto& predicted = tank_stage_one_[k];
        const long double m1 = static_cast<long double>(predicted.volume) *
                               static_cast<long double>(predicted.concentration);
        const long double m2 = m1 + h * (rates2.incoming_mass - rates2.outgoing_mass);
        const long double m_new = 0.5L * (m0 + m2);
        if (!std::isfinite(v_new) || v_new < -1e-9L * std::max(1.0L, v0) ||
            !std::isfinite(m_new) || m_new < -1e-7L * std::max(1.0L, m0)) {
            throw std::runtime_error("tank left its valid inventory range in " +
                                     tank_label(plan_, k));
        }
        const long double v_committed = v_new > 0 ? v_new : 0.0L;
        const long double c_new = v_committed > 1e-18L ? m_new / v_committed : 0.0L;
        tank_states_[k].volume = static_cast<double>(v_committed);
        tank_states_[k].concentration = static_cast<double>(std::max(0.0L, c_new));
    }
    for (std::size_t i = 0; i < plan_.ports.size(); ++i) {
        const auto& flow = period.port_flows[i];
        const auto volume = litres_per_second(flow.rate) * dt;
        integral_.port_volume[i] = volume;
        if (plan_.ports[i].kind == PortKind::supply) {
            integral_.port_mass[i] = volume * flow.concentration;
        } else {
            integral_.port_mass[i] = average_entire_step(first_.outlet_mass_rates[i],
                                                         second_.outlet_mass_rates[i], dt);
        }
    }
    for (std::size_t i = 0; i < plan_.pipes.size(); ++i) {
        integral_.pipe_in[i] = average_entire_step(first_.pipes[i].entering, second_.pipes[i].entering, dt);
        integral_.pipe_out[i] = average_entire_step(first_.pipes[i].leaving, second_.pipes[i].leaving, dt);
    }
    for (std::size_t i = 0; i < field.size(); ++i) {
        field[i] = 0.5 * (field[i] + stage_two_[i]);
    }
    return integral_;
}

}
