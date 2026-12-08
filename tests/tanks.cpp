#include "tests/support.hpp"
#include "delivery/output.hpp"

#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <vector>

namespace {
using namespace test;

// Canonical retain -> hold -> reverse-deliver rig (single-cell link so the
// whole small network is a set of perfectly mixed compartments).
const std::string tank_plan = R"(
tracer-plan 1
step 100000
node near
node far
tank barrel far 30 5 8
pipe link near far 1 1 1 0
supply near_feed near
supply far_feed far
outlet near_draw near
outlet far_draw far
period retain 1000000
flow link 2000
terminal near_feed 2000 2
terminal far_feed 0 0
terminal near_draw 0
terminal far_draw 0
end
period hold 200000
flow link 0
terminal near_feed 0 0
terminal far_feed 0 0
terminal near_draw 0
terminal far_draw 0
end
period deliver 1000000
flow link -1500
terminal near_feed 0 0
terminal far_feed 0 0
terminal near_draw 1500
terminal far_draw 0
end
window old_batch near_draw 1200000 2200000 1.4 5
window quiet far_draw 0 2200000 0 0
)";

struct ReferenceOutcome {
    double link_after_retain{};
    double tank_v_retain_end{};
    double tank_c_retain_end{};
    double tank_v_final{};
    double tank_c_final{};
    double receipt_volume{};
    double receipt_mass{};
    double receipt_assay{};
};

// Independent reference: fine fixed-step RK4 integration of the compartment
// ODEs written from the physical balances, sharing no code with the solver.
ReferenceOutcome independent_reference(Time d1, Time d3, Rate qf, double cf, Rate qr,
                                      double link_volume, double capacity, double v0,
                                      double c0, double link_initial, double dt_us) {
    using S = std::array<long double, 4>;  // link C, tank V, tank C, delivered mass
    const long double Qf = static_cast<long double>(qf) / 1000.0L;
    const long double Qr = static_cast<long double>(qr) / 1000.0L;
    const long double Vl = link_volume;
    const long double Cap = capacity;
    (void)Cap;
    auto rk4 = [](const S& s, auto deriv, long double h) {
        const S k1 = deriv(s);
        S p2{s[0] + 0.5L * h * k1[0], s[1] + 0.5L * h * k1[1],
             s[2] + 0.5L * h * k1[2], s[3] + 0.5L * h * k1[3]};
        const S k2 = deriv(p2);
        S p3{s[0] + 0.5L * h * k2[0], s[1] + 0.5L * h * k2[1],
             s[2] + 0.5L * h * k2[2], s[3] + 0.5L * h * k2[3]};
        const S k3 = deriv(p3);
        S p4{s[0] + h * k3[0], s[1] + h * k3[1], s[2] + h * k3[2],
             s[3] + h * k3[3]};
        const S k4 = deriv(p4);
        return S{s[0] + h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
                 s[1] + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]),
                 s[2] + h / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]),
                 s[3] + h / 6 * (k1[3] + 2 * k2[3] + 2 * k3[3] + k4[3])};
    };
    auto run = [&](Time duration, S state, auto deriv) {
        const std::uint64_t n = std::max<std::uint64_t>(1, static_cast<std::uint64_t>(
            std::llround(static_cast<long double>(duration) / dt_us)));
        const long double h = static_cast<long double>(duration) / n / 1.0e6L;
        for (std::uint64_t i = 0; i < n; ++i) {
            state = rk4(state, deriv, h);
        }
        return state;
    };

    S s{link_initial, v0, c0, 0.0L};
    // Retain: link CSTR fed at Cf; link effluent feeds the tank which gains Qf.
    s = run(d1, s, [&](const S& x) -> S {
        const long double cl = x[0], v = x[1], c = x[2];
        return {Qf / Vl * (cf - cl), Qf, Qf * (cl - c) / v, 0.0L};
    });
    const ReferenceOutcome after_retain{static_cast<double>(s[0]), static_cast<double>(s[1]),
                                        static_cast<double>(s[2]), 0, 0, 0, 0, 0};
    // Hold is a zero-flow interval: state is unchanged.
    // Deliver (reversed): link fed by tank C at the far boundary; link effluent
    // leaves at near into the collection; tank drains Qr with C constant.
    s = run(d3, s, [&](const S& x) -> S {
        const long double cl = x[0], c = x[2];
        return {Qr / Vl * (c - cl), -Qr, 0.0L, Qr * cl};
    });
    ReferenceOutcome out = after_retain;
    out.tank_v_final = static_cast<double>(s[1]);
    out.tank_c_final = static_cast<double>(s[2]);
    out.receipt_volume = static_cast<double>(Qr * static_cast<long double>(d3) / 1.0e6L);
    out.receipt_mass = static_cast<double>(s[3]);
    out.receipt_assay = out.receipt_mass / out.receipt_volume;
    return out;
}

std::string plan_with_step(Time step) {
    return replace(tank_plan, "step 100000", "step " + std::to_string(step));
}

void tank_declaration_shapes_and_validation() {
    const auto p = decode(tank_plan);
    check(p.tanks.size() == 1, "one tank declared");
    check(p.tanks[0].name == "barrel" && p.tanks[0].node == 1, "named tank references far node");
    close(p.tanks[0].capacity, 30, 0, "capacity parsed");
    close(p.tanks[0].initial_volume, 5, 0, "initial volume parsed");
    close(p.tanks[0].initial, 8, 0, "initial assay parsed");
    check(p.tank_at_node(1) == 0 && p.tank_at_node(0) == std::numeric_limits<std::size_t>::max(),
          "tank node lookup");
    const auto trajectory = tank_trajectory(p);
    check(trajectory.size() == 1 && trajectory[0].size() == 3, "trajectory per period");
    close(static_cast<double>(trajectory[0][0]), 7, 1e-12, "retain projects +2 L");
    close(static_cast<double>(trajectory[0][1]), 7, 1e-12, "hold preserves volume");
    close(static_cast<double>(trajectory[0][2]), 5.5, 1e-12, "deliver projects -1.5 L");

    const auto attached = decode(replace(tank_plan, "tank barrel far 30 5 8", "tank far 30 5 8"));
    check(attached.tanks[0].name.empty() && attached.tanks[0].node == 1, "node-attached tank shape");
    const auto alias = decode(replace(tank_plan, "tank barrel far 30 5 8",
                                      "reservoir barrel far 30 5 8"));
    check(alias.tanks[0].name == "barrel", "tank keyword alias accepted");
    const auto magic = decode(replace(tank_plan, "tank barrel far 30 5 8",
                                      "cylinder barrel far 30 5 8"));
    check(magic.tanks.size() == 1 && magic.tanks[0].node == 1, "tank-shaped keyword fallback");
    auto extended = tank_plan;
    extended = replace(extended, "node far\n", "node far 30 5 8\n");
    extended = replace(extended, "tank barrel far 30 5 8\n", "");
    const auto ext = decode(extended);
    check(ext.tanks.size() == 1 && ext.tanks[0].initial == 8, "extended node record declares tank");

    rejects([&] {
        decode(replace(tank_plan, "tank barrel far 30 5 8\n",
                       "tank barrel far 30 5 8\ntank other far 10 1 1\n"));
    }, "duplicate tank");
    rejects([&] { decode(replace(tank_plan, "tank barrel far 30 5 8", "tank barrel far 30 31 8")); },
            "capacity");
    rejects([&] { decode(replace(tank_plan, "tank barrel far 30 5 8", "tank barrel far 6.5 5 8")); },
            "capacity");
    rejects([&] { decode(replace(tank_plan, "period deliver 1000000", "period deliver 6000000")); },
            "empty");
}

void canonical_retain_reverse_accounting() {
    const auto p = decode(tank_plan);
    const auto reference = independent_reference(1000000, 1000000, 2000, 2.0, 1500, 1.0, 30.0,
                                                 5.0, 8.0, 0.0, 2000.0);
    const auto r = perform(p);
    check(r.receipts.size() == 2 && r.periods.size() == 3, "two windows over three periods");
    const auto& ticket = r.receipts[0];
    close(ticket.delivered.volume, 1.5, 1e-12, "receipt uses actual delivered volume");
    close(ticket.delivered.mass, reference.receipt_mass, 0.02, "receipt mass tracks mixed reference");
    close(ticket.delivered.assay(), reference.receipt_assay, 0.02, "receipt assay is volume weighted");
    check(ticket.decision == Decision::accepted, "old-batch certificate accepted against its limits");
    check(r.receipts[1].decision == Decision::no_volume, "closed far outlet has no delivery");
    check(r.tanks.size() == 1, "run summary carries tank state");
    close(r.tanks[0].volume, 5.5, 1e-9, "final tank volume");
    close(r.tanks[0].concentration, reference.tank_c_final, 0.02, "final tank assay vs reference");

    const auto& retain = r.periods[0].tanks[0];
    const auto& hold = r.periods[1].tanks[0];
    const auto& deliver = r.periods[2].tanks[0];
    close(retain.before_volume, 5, 1e-12, "retain tank before volume");
    close(retain.after_volume, 7, 1e-9, "retain tank after volume");
    close(retain.incoming_volume, 2, 1e-12, "retain accumulates feed volume");
    close(retain.outgoing_volume, 0, 0, "retain has no tank outflow");
    check(std::abs(retain.volume_residual()) < 1e-9 && std::abs(retain.mass_residual()) < 1e-7,
          "retain tank stock reconciles");
    close(hold.before_volume, 7, 1e-12, "hold starts with retained stock");
    close(hold.after_volume, 7, 1e-12, "hold preserves tank volume");
    close(hold.incoming_volume + hold.outgoing_volume, 0, 0, "hold moves no tank liquid");
    close(deliver.before_volume, 7, 1e-12, "deliver starts from retained stock");
    close(deliver.after_volume, 5.5, 1e-9, "deliver drains exactly the reverse delivery");
    close(deliver.outgoing_volume, 1.5, 1e-12, "tank outflow equals reverse terminal volume");
    close(deliver.incoming_volume, 0, 0, "reverse phase has no tank inflow");
    check(std::abs(deliver.volume_residual()) < 1e-9 && std::abs(deliver.mass_residual()) < 1e-7,
          "deliver tank stock reconciles");
    // The tank mass leaving during the drain is the retained barrel assay times
    // the delivered volume; the barrel concentration stays flat while draining.
    close(deliver.outgoing_mass, deliver.before_mass - deliver.after_mass, 1e-6,
          "drain mass closes the tank inventory");

    for (const auto& period : r.periods) {
        close(period.conservation_residual, 0, 1e-10, "network mass reconciles with tank stock");
        for (const auto& stock : period.stocks) {
            close(stock.residual(), 0, 1e-10, "pipe segment reconciles");
        }
    }
    const auto& far_retain = r.periods[0].nodes[1];
    close(far_retain.tank_change.volume, 2, 1e-12, "junction reports tank filling");
    close(far_retain.volume_residual(), 0, 1e-10, "far junction closes with storage term");
    const auto& far_deliver = r.periods[2].nodes[1];
    close(far_deliver.tank_change.volume, -1.5, 1e-12, "junction reports tank drain");
    close(far_deliver.volume_residual(), 0, 1e-10, "far reverse junction closes");
    const auto& near_deliver = r.periods[2].nodes[0];
    close(near_deliver.withdrawn.volume, 1.5, 1e-12, "switched receiver draws actual volume");
    close(near_deliver.pipe_arrivals.volume, 1.5, 1e-12, "reversed link delivers to receiver");
    close(near_deliver.volume_residual(), 0, 1e-10, "near receiver junction closes");

    std::ostringstream tanks_csv, junctions_csv, receipts_csv;
    write_tanks(tanks_csv, p, r);
    write_junctions(junctions_csv, p, r);
    write_receipts(receipts_csv, p, r);
    const auto tanks_text = tanks_csv.str();
    check(tanks_text.find("period,tank,junction,capacity_L") != std::string::npos, "tanks csv header");
    check(tanks_text.find("retain,barrel,far,30,") != std::string::npos, "tanks csv retain row");
    check(tanks_text.find("deliver,barrel,far,30,") != std::string::npos, "tanks csv deliver row");
    check(std::count(tanks_text.begin(), tanks_text.end(), '\n') == 4, "one tanks row per period");
    check(junctions_csv.str().find(
              "period,junction,external_in_L,pipe_in_L,pipe_out_L,external_out_L,"
              "external_in_mg,pipe_in_mg,pipe_out_mg,external_out_mg,volume_residual_L,mass_residual_mg") !=
              std::string::npos,
          "junctions csv keeps its stable schema while closing with tank storage");
    check(receipts_csv.str().find("old_batch,near_draw,1200000,2200000,") != std::string::npos,
          "receipt serializes the actual window row");
    std::cout << "canonical reference assay=" << reference.receipt_assay
              << " solver assay=" << ticket.delivered.assay()
              << " tank C ref=" << reference.tank_c_final
              << " solver=" << r.tanks[0].concentration << '\n';
}

void independent_reference_converges_with_refinement() {
    const auto reference = independent_reference(1000000, 1000000, 2000, 2.0, 1500, 1.0, 30.0,
                                                 5.0, 8.0, 0.0, 2000.0);
    const double steps[] = {200000, 100000, 50000};
    double previous_error = 1e300;
    double previous_tank_error = 1e300;
    for (Time step : steps) {
        const auto p = decode(plan_with_step(step));
        const auto r = perform(p);
        const double assay_error = std::abs(r.receipts[0].delivered.assay() - reference.receipt_assay);
        const double tank_error = std::abs(r.tanks[0].concentration - reference.tank_c_final);
        std::cout << "step=" << step << " receipt assay error=" << assay_error
                  << " tank C error=" << tank_error << " steps=" << r.steps << '\n';
        if (previous_error < 1e299) {
            check(previous_error / assay_error > 3.0, "receipt concentration converges ~second order");
            check(previous_tank_error / tank_error > 3.0, "tank concentration converges ~second order");
        }
        previous_error = assay_error;
        previous_tank_error = tank_error;
        check(assay_error < 0.01, "fine receipt assay matches independent reference");
        check(tank_error < 0.005, "fine tank assay matches independent reference");
    }
}

void spatial_refinement_stabilizes_tank() {
    double previous_assay = 0;
    double previous_tank_c = 0;
    double previous_delta = 1e300;
    for (std::size_t cells : {1u, 2u, 4u, 8u, 16u}) {
        auto text = replace(tank_plan, "step 100000", "step 10000");
        text = replace(text, "pipe link near far 1 1 1 0",
                       "pipe link near far " + std::to_string(cells) + " 1 1 0");
        const auto p = decode(text);
        const auto r = perform(p);
        for (const auto& period : r.periods) {
            close(period.conservation_residual, 0, 1e-10, "refined network conserves mass");
        }
        const double assay = r.receipts[0].delivered.assay();
        const double tank_c = r.tanks[0].concentration;
        std::cout << "cells=" << cells << " receipt assay=" << assay << " tank C=" << tank_c
                  << " steps=" << r.steps << '\n';
        check(r.tanks[0].volume > 5.4 && r.tanks[0].volume < 5.6, "tank volume grid independent");
        if (cells >= 2) {
            const double delta = std::abs(assay - previous_assay);
            check(delta < previous_delta, "receipt assay converges under cell refinement");
            previous_delta = delta;
        }
        if (cells == 16) {
            check(std::abs(assay - previous_assay) < 0.03, "fine cell grids agree on receipt assay");
            check(std::abs(tank_c - previous_tank_c) < 0.01, "fine cell grids agree on tank assay");
        }
        previous_assay = assay;
        previous_tank_c = tank_c;
    }
}

const std::string drain_exact_plan = R"(
tracer-plan 1
step 100000
node a
node b
tank b 10 2 5
pipe link a b 1 1 1 0
supply src a
outlet cup a
period drain 2000000
flow link -1000
terminal src 0 0
terminal cup 1000
end
)";

const std::string fill_exact_plan = R"(
tracer-plan 1
step 100000
node a
node b
tank b 10 8 5
pipe link a b 1 1 1 0
supply src a
outlet cup a
period fill 2000000
flow link 1000
terminal src 1000 3
terminal cup 0
end
)";

void exact_boundary_inventories_are_supported() {
    const auto drained = decode(drain_exact_plan);
    const auto rd = perform(drained);
    close(rd.tanks[0].volume, 0, 1e-9, "tank may drain exactly to empty");
    close(rd.periods[0].tanks[0].after_volume, 0, 1e-9, "empty endpoint recorded");
    close(rd.periods[0].tanks[0].outgoing_volume, 2, 1e-12, "all initial liquid withdrawn");
    check(std::abs(rd.periods[0].tanks[0].mass_residual()) < 1e-7, "exact drain reconciles");
    close(rd.periods[0].ports[1].total.volume, 2, 1e-12, "drain outlet receives the volume");

    const auto filled = decode(fill_exact_plan);
    const auto rf = perform(filled);
    close(rf.tanks[0].volume, 10, 1e-9, "tank may finish exactly at capacity");
    close(rf.periods[0].tanks[0].after_volume, 10, 1e-9, "full endpoint recorded");
    check(std::abs(rf.periods[0].tanks[0].volume_residual()) < 1e-9, "exact fill reconciles");

    rejects([&] {
        decode(R"(
tracer-plan 1
step 100000
node a
node b
tank b 10 2 5
pipe link a b 1 1 1 0
supply src a
outlet cup a
period drain 3000000
flow link -1000
terminal src 0 0
terminal cup 1000
end
)");
    }, "empty");
    rejects([&] {
        decode(R"(
tracer-plan 1
step 100000
node a
node b
tank b 10 9 5
pipe link a b 1 1 1 0
supply src a
outlet cup a
period fill 2000000
flow link 1000
terminal src 1000 3
terminal cup 0
end
)");
    }, "capacity");
}

const std::string tee_plan = R"(
tracer-plan 1
step 100000
node west
node east
node mix
node depot
tank barrel depot 50 20 3
pipe west_line west mix 1 2 2 4
pipe east_line east mix 1 1 1 1
pipe trunk mix depot 1 1 1 2
supply west_feed west
supply east_feed east
supply depot_flush depot
outlet depot_draw depot
outlet west_draw west
outlet east_draw east
period forward 1000000
flow west_line 900
flow east_line 300
flow trunk 1200
terminal west_feed 900 12
terminal east_feed 300 0
terminal depot_flush 0 0
terminal depot_draw 1200
terminal west_draw 0
terminal east_draw 0
end
period reverse 710000
flow west_line -400
flow east_line -800
flow trunk -1200
terminal west_feed 0 12
terminal east_feed 0 0
terminal depot_flush 1200 0.25
terminal depot_draw 0
terminal west_draw 400
terminal east_draw 800
end
)";

void tank_at_three_way_tee_counts_only_incident_streams() {
    // The cylinder sits at depot and touches only trunk; west_line and
    // east_line are unrelated segments and must never enter its account.
    const auto p = decode(tee_plan);
    check(p.tanks.size() == 1 && p.tanks[0].node == 3, "tank attached at depot");
    const auto r = perform(p);
    check(r.periods.size() == 2, "two tee periods reported");
    const auto& forward = r.periods[0].tanks[0];
    close(forward.before_volume, 20, 0, "tee tank initial volume");
    close(forward.after_volume, 20, 1e-9, "balanced tee keeps volume");
    close(forward.incoming_volume, 1.2, 1e-12, "only trunk arrives at the tank");
    close(forward.outgoing_volume, 1.2, 1e-12, "only depot_draw leaves the tank");
    check(std::abs(forward.volume_residual()) < 1e-9 && std::abs(forward.mass_residual()) < 1e-7,
          "forward tee tank reconciles");
    const auto& reverse = r.periods[1].tanks[0];
    close(reverse.incoming_volume, 0.852, 1e-12, "flush supply volume in reverse");
    close(reverse.outgoing_volume, 0.852, 1e-12, "reversed trunk drains the tank branch");
    check(std::abs(reverse.volume_residual()) < 1e-9 && std::abs(reverse.mass_residual()) < 1e-7,
          "reverse tee tank reconciles");
    for (const auto& period : r.periods) {
        close(period.conservation_residual, 0, 1e-10, "tee network mass conserves");
        for (const auto& node : period.nodes) {
            close(node.volume_residual(), 0, 1e-9, "every tee junction closes");
            close(node.mass_residual(), 0, 1e-9, "every tee junction mass closes");
        }
    }
    // The non-tank branches keep their own delivery accounting.
    close(r.periods[1].ports[4].total.volume, 0.284, 1e-12, "west draw volume");
    close(r.periods[1].ports[5].total.volume, 0.568, 1e-12, "east draw volume");
}

void multiple_tanks_keep_independent_accounts() {
    const std::string text = R"(
tracer-plan 1
step 100000
node src
node t1
node t2
node out
tank A t1 10 2 9
tank B t2 10 1 1
pipe l1 src t1 1 1 1 0
pipe l2 t1 t2 1 1 1 0
pipe l3 t2 out 1 1 1 0
supply feed src
outlet cup out
period fill 1000000
flow l1 1000
flow l2 500
flow l3 500
terminal feed 1000 4
terminal cup 500
end
window delivered cup 0 1000000 0.4 10
)";
    const auto p = decode(text);
    check(p.tanks.size() == 2 && p.tanks[0].name == "A" && p.tanks[1].name == "B",
          "two cylinders declared in order");
    const auto r = perform(p);
    check(r.tanks.size() == 2, "run summary carries both tank states");
    const auto& a = r.periods[0].tanks[0];
    const auto& b = r.periods[0].tanks[1];
    close(a.before_volume, 2, 0, "tank A start");
    close(a.after_volume, 2.5, 1e-9, "tank A accumulates its net half-litre");
    close(a.incoming_volume, 1.0, 1e-12, "tank A gross inlet");
    close(a.outgoing_volume, 0.5, 1e-12, "tank A gross outlet");
    check(std::abs(a.volume_residual()) < 1e-9 && std::abs(a.mass_residual()) < 1e-7,
          "tank A reconciles");
    close(b.before_volume, 1, 0, "tank B start");
    close(b.after_volume, 1, 1e-9, "tank B is flow-through at constant volume");
    close(b.incoming_volume, 0.5, 1e-12, "tank B inlet");
    close(b.outgoing_volume, 0.5, 1e-12, "tank B outlet");
    check(std::abs(b.volume_residual()) < 1e-9 && std::abs(b.mass_residual()) < 1e-7,
          "tank B reconciles");
    close(r.receipts[0].delivered.volume, 0.5, 1e-12, "downstream receipt volume");
    check(r.receipts[0].decision == Decision::accepted, "two-tank chain certificate");
}

}  // namespace

int main() {
    return test::suite([] {
        tank_declaration_shapes_and_validation();
        canonical_retain_reverse_accounting();
        independent_reference_converges_with_refinement();
        spatial_refinement_stabilizes_tank();
        exact_boundary_inventories_are_supported();
        tank_at_three_way_tee_counts_only_incident_streams();
        multiple_tanks_keep_independent_accounts();
    });
}
