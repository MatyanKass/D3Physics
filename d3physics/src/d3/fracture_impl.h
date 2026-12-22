// D3 Physics 3D: what Fracture is made of. Internal; the public side is d3/physics/d3/fracture.h.
#pragma once

#include <memory>
#include <vector>

#include "d3/core/math.h"
#include "d3/physics/d3/fracture.h"
#include "fracture_cut.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

using cut::V;

// One convex solid of a breakable body = one shape in the world.
struct Piece {
    int32_t shape = -1;                // id in the world
    Transform pose;                    // of the shape in the frame of the body
    ShapeType type = ShapeType::Hull;  // as it is in the world; spheres, boxes, capsules get a hull when cut
    Vec3 half;
    float radius = 0;
    std::shared_ptr<const Hull> hull;
    std::vector<uint8_t> faces;        // FaceKind; empty: all outer
    Vec3 origin;                       // in the original solid
    int32_t source = 0;
    int16_t material = 0;
    int16_t generation = 0;
    float damage = 0;
    float density = 0;                 // kg/m^3
    float volume = 0;                  // m^3
    Vec3 center;                       // of mass, in the frame of the body
    Vec3 grain;                        // wood: along the fibres, frame of the shape
    int32_t def = -1;                  // only during a commit: the ShapeDef to make it with
    bool dead = false;                 // cut up or fallen out; dropped by the next commit
};

// Glue between two pieces, or between a piece and the world (b = -1). In the frame of the body.
struct Bond {
    int32_t a = -1, b = -1;
    int32_t material = 0;
    Vec3 at, n, t1;                    // middle, normal from a to b, first axis in the plane
    float area = 0, i1 = 0, i2 = 0, c1 = 0, c2 = 0;
    float strength = 1;                // raised by standsAsBuilt
    float stiff = 1;                   // falls when a ductile bond yields
    float health = 1;                  // falls when it is hit
    float load = 0;                    // of the last solution, 1 = breaks
    bool broken = false;
};

// Forces in a structure under a static load. Pieces are rigid, bonds are short beams: the
// displacements solve K x = f, found by conjugate gradients. The preconditioner is a block
// incomplete factorisation that eliminates the pieces from the far ends towards the supports; for
// structures without loops (columns, cantilevers, chains) it is the exact inverse.
class StressSolver {
public:
    // Takes over displacements of the pieces that were there before; `from[i]`: old number or -1.
    void build(const std::vector<Piece>& pieces, const std::vector<Bond>& bonds, const std::vector<FractureMaterial>& mats, const std::vector<int32_t>* from = nullptr);
    void setLoad(int piece, V force, V torque) { double* f = &f_[size_t(piece) * 6]; f[0] = force.x; f[1] = force.y; f[2] = force.z; f[3] = torque.x; f[4] = torque.y; f[5] = torque.z; }
    void start();                          // after new loads
    int iterate(int most);                 // returns the number of iterations done
    bool solved() const { return solved_; }
    void evaluate(std::vector<Bond>& bonds, const std::vector<FractureMaterial>& mats, float strength) const;  // fills Bond::load
    double residual() const { return start_ > 0 ? std::sqrt(rz_ / start_) : 0; }
    size_t bytes() const;
    double tolerance = 1e-7;               // of the energy of the error: stresses to a few tenths of a percent

private:
    struct Beam { int32_t a, b; int32_t bond; V ra, rb; double k; double rr[6]; };  // rr: xx yy zz xy xz yz
    void multiply(const std::vector<double>& x, std::vector<double>& y) const;
    void precondition(const std::vector<double>& r, std::vector<double>& z) const;
    void factor();
    void coarse();
    int n_ = 0;
    // The slow part of the error is large regions that move as a whole. They are caught by a second,
    // tiny problem: the pieces in a few groups, each group rigid.
    int groups_ = 0;                           // 0: not worth it
    std::vector<int32_t> group_;               // of each piece
    std::vector<V> arm_, center_;              // from the middle of the group to the piece; centres of the pieces
    std::vector<double> chol_;                 // 6 groups squared, lower triangle, inverse diagonal
    mutable std::vector<double> small_;
    std::vector<Beam> beams_;
    std::vector<int32_t> order_, rank_;        // elimination order, and the place of each piece in it
    std::vector<int32_t> first_, item_;        // beams of each piece
    std::vector<double> inv_;                  // 36 per piece
    std::vector<double> x_, r_, z_, p_, q_, f_;
    double rz_ = 0, start_ = 0;
    int iterations_ = 0;
    bool solved_ = false;
};

struct Object {
    int32_t body = -1;
    std::vector<Piece> pieces;
    std::vector<Bond> bonds;
    bool anchored = false;             // static, held by bonds to the world
    bool debris = false;
    bool standsAsBuilt = false;
    int32_t bondMaterial = -1;
    float gap = 0.02f;
    float age = 0;
    DVec3 restAt;                      // where a piece of debris was at the last look, see settle()
    Quat restTurn;
    float restTime = 0;                // s since then
    float slowTime = 0;                // s that it has been crawling on something
    // stress
    enum Phase : uint8_t { Quiet, Rebuild, Solve } phase = Quiet;
    std::vector<StressSolver> solver;  // none or one
    int32_t waited = 0;                // steps that cutting went first
    std::vector<int32_t> from;         // old numbers of the pieces since the last build
    std::vector<Vec3> contactForce, contactTorque;  // per piece, smoothed; about the centre of the piece, frame of the body
    std::vector<Vec3> solvedForce;     // what the last solution was made for
    float weight = 0;                  // N, of an average piece
    bool alive = false;
};

struct Blow {                          // a hit on its way to be worked off
    int32_t body = -1, shape = -1;
    Vec3 point, dir;                   // frame of the body (it may move while the blow waits); dir: into it
    float energy = 0;                  // J
    int32_t other = -1;                // the other body, -1: the world or nobody
    float impulse = 0, restitution = 0;
    float size = 0;                    // m, of the thing that hits
    float speed = 0;                   // m/s, 0: unknown
    bool ahead = false;                // has not happened yet, see lookAhead()
    bool cutOnly = false;              // its bonds have had their share, only the cutting had to wait
    bool fresh = false;                // from this very step: energy can still be given back
    int32_t cells = 0;                 // > 0: cut into that many, whatever it takes
};

struct Fracture::Data {
    World* world = nullptr;
    FractureParams* params = nullptr;
    std::vector<FractureMaterial> materials;
    std::vector<Object> objects;
    std::vector<int32_t> freeObjects;
    std::vector<int32_t> objectOf;     // by slot of the body; -1
    std::vector<int32_t> pieceOf;      // by slot of the shape: number in its object
    std::vector<Blow> queue;
    std::vector<Blow> asked;           // from hit() and blast()
    std::vector<CrackEvent> cracks;
    std::vector<SplitEvent> splits;
    std::vector<DustEvent> dust;
    std::vector<GoneEvent> gone;
    FractureStats stats;
    uint64_t steps = 0, cutsEver = 0;
    int32_t share = 1;                 // blows of this step still to come: they divide the piece budget
    int32_t settled = 0;               // pieces of debris that lie still but are awake
    std::vector<Vec3> pushes, twists;  // scratch of loads()
    std::vector<uint64_t> struck;
    std::vector<Blow> later;           // of this step: no pieces left for them
    int32_t sources = 0;
    int32_t debris = 0;
    int32_t turn = 0;                  // whose stress is worked on next

    const FractureMaterial& mat(int i) const { return materials[size_t(i < 0 || size_t(i) >= materials.size() ? 0 : i)]; }
    Object* find(int body);
    const Object* find(int body) const { return const_cast<Data*>(this)->find(body); }
    int newObject(int body);
    void forget(int object);
    void index(int object);            // pieceOf for all its shapes
    std::shared_ptr<const Hull> hullOf(Piece& p) const;

    // fracture_build.cpp
    bool adopt(int body, const BreakableDef& def, const std::vector<int>* materials);
    void glue(Object& o, const BreakableDef& def);
    bool bondBetween(const Object& o, const Piece& a, const Hull& ha, const Piece& b, const Hull& hb, Bond& out) const;
    void connectLoose(Object& o);

    // fracture_pattern.cpp
    struct Plan {                      // how to cut one piece
        std::vector<V> seeds;
        cut::Metric metric;
        std::vector<V> sideN;          // planes around the damaged region (inside: dot(n, x) <= d)
        std::vector<double> sideD;
        double radius = 0;
    };
    struct Look { V thin; double thick = 0, side = 0, longest = 0; bool plate = false; V longAxis; };  // the build of a solid
    static Look lookAt(const cut::Poly& p, double volume);
    void planCut(const cut::Poly& solid, double volume, const Look& look, const FractureMaterial& m, V point, V dir, V grain, double radius, bool whole, int cells, uint64_t seed, Plan& out) const;

    // fracture.cpp
    struct Loose { Piece piece; };
    struct Commit {                    // what a body goes through in one step
        std::vector<Piece> loose;      // cells that become bodies of their own
        std::vector<ShapeDef> defs;    // surfaces of the new pieces
        V blow;                        // where the pieces fly away from, frame of the body
        double scatter = 0;            // J
        bool changed = false, reshaped = false;
    };
    void gather();                     // hits of the world -> queue
    void work();
    void strike(Object& o, const Blow& b, Commit& c);
    void dent(Object& o, int piece, const Blow& b, Commit& c, CrackEvent& e);
    int cellsFor(const Look& look, const FractureMaterial& m, double volume, double radius, bool whole, double ratio) const;
    bool cutPiece(Object& o, int piece, const Blow& b, const Look& look, double radius, bool whole, int cells, double energy, Commit& c, CrackEvent& e, double& paid);
    void flood(Object& o, int piece, const Blow& b, double budget, CrackEvent& e, double& paid);
    void giveBack(const Blow& b, double energy);
    void charge(const Blow& b, double energy);
    void settle(Object& o, float dt);
    void sleepHeaps();
    void lookAhead(float dt);
    void shove(const std::vector<int>& movers, const std::vector<int>& made, float dt);
    struct Meeting { double k = 0, closing = 0; Vec3 dir; DVec3 at; };  // 1/kg, m/s
    Meeting meet(const Blow& b) const;
    void commit(int object, Commit& c, std::vector<int>* made = nullptr);
    int parts(const Object& o, std::vector<int32_t>& part) const;  // part 0: held by the world, if anchored
    int spawn(const Object& parent, const Body& was, std::vector<Piece>& pieces, std::vector<Bond>& bonds, const std::vector<ShapeDef>& defs);
    ShapeDef defOf(int shape) const;
    void attach(int slot, Piece& p, const ShapeDef& def, int32_t& tail);
    void crack(const Object& o, CrackEvent& e, V point, V dir);
    uint64_t nextSeed() { return (uint64_t(params->seed) << 32) ^ (++cutsEver * 0x9E3779B97F4A7C15ULL); }

    void stress(float dt);
    bool loads(Object& o, float dt);   // true: they are no longer those of the last solution
    void setLoads(Object& o);
    void overload(int object);         // breaks what carries too much
    void solveAll(Object& o);
    void tidyDebris(float dt);
};

inline V turnV(Quat q, V v) { return cut::toV(rotate(q, cut::toF(v))); }

}  // namespace d3::phys::dim3
