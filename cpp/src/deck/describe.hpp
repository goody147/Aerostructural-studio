/*
 * SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 RotorDyn Studio contributors
 *
 * describe.hpp - what a report shows of a deck and its model: the texts of the deck, its parameters, the analyses and
 * sensors by type, and a picture of the model made of simple shapes.
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "deck/builder.hpp"
#include "deck/info.hpp"
#include "deck/lateral.hpp"

namespace rd {
namespace deck {

// shapes of the model at rest [m]
struct Picture {
    // lateral model, seen from the side: radii against the position along the shafts
    struct Segment {
        double x0, x1, outer, inner;
    };
    struct Body {
        std::string name;
        bool turns;
        std::vector<Segment> segments;
    };
    struct Disk {  // round disk with the mass and the inertias of the disk, or its size if the deck gives it
        std::string name;
        double x, radius, width;
        bool turns;
    };
    struct Link {  // from the surface of its first point to that of the second one; ground: beyond the model
        std::string name;
        double x, r0, r1;
        bool ground;
    };
    std::vector<Body> bodies;
    std::vector<Disk> disks;
    std::vector<Link> links;
    // multibody model: lines through points in space
    struct Line {
        // BODY: mass center, and the node if it lies elsewhere; SURFACE: circle of a propeller; GEAR: pitch circle;
        // ARM: from the node of a body to a joint that it holds at another place
        enum Kind { BEAM = 0, SPRING, BODY, SURFACE, GEAR, ARM };
        std::string name;
        Kind kind;
        std::vector<std::array<double, 3>> points;
        double outer = 0.0, inner = 0.0;  // radii of a beam with a round section
    };
    std::vector<Line> lines;
    std::array<double, 3> up{{0.0, 0.0, 1.0}};  // against the gravity of the model, if it has one
    bool empty() const { return bodies.empty() && disks.empty() && lines.empty(); }
};

struct DeckView {
    bool lateral = false;
    std::string summary;  // numbers of parts and unknowns
    DeckInfo info;
    std::vector<std::pair<std::string, double>> params, points;
    struct Named {
        std::string name, type;
        std::string detail;  // unit of a sensor of the lateral model: m, m/s or m/s^2
    };
    std::vector<Named> analyses, sensors;  // names and types (keywords of the deck)
    std::vector<std::string> not_run;      // analyses that the run left out (option -a)
    std::vector<std::string> notes;
    std::string study;  // parameter of a parameter study
    // after a run with a parameter study: its values, each with the texts, results and graphs that its parameters give
    std::vector<std::pair<double, DeckInfo>> study_info;
    const DeckInfo& info_at(double value) const;  // of this value of the study; info if there is none
    Picture picture;
};

// the information blocks with these parameters and operating points
DeckInfo info_of(const std::vector<Block>& blocks, const std::vector<std::pair<std::string, double>>& params,
                 const std::vector<std::pair<std::string, double>>& points);
std::shared_ptr<const DeckView> describe(const std::vector<Block>& blocks, const BuiltModel& b);
std::shared_ptr<const DeckView> describe(const std::vector<Block>& blocks, const LatDeck& d, int nodes, int unknowns);

}  // namespace deck
}  // namespace rd
