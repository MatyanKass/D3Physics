#include "models.h"

namespace models {

const Material& material(MaterialId id) {
    using T = TextureId;
    using M = Material;
    static const Material table[size_t(MaterialId::Count)] = {
        // name            colour                  alpha rough  metal coat  emission            texture        detail lamp      tint   cutout two sides
        {"paint",         {0.62f, 0.115f, 0.012f}, 1,    0.38f, 0.45f, 1,   {0, 0, 0},          T::Flakes,     0.0f, M::Always, true,  false, false},
        {"paint dark",    {0.012f, 0.013f, 0.015f},1,    0.30f, 0.0f,  1,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"black plastic", {0.018f, 0.018f, 0.019f},1,    0.62f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"gap",           {0.003f, 0.003f, 0.003f},1,    0.90f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"chrome",        {0.75f, 0.76f, 0.78f},   1,    0.10f, 1.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"rim",           {0.50f, 0.51f, 0.53f},   1,    0.24f, 1.0f,  0.5f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"rim dark",      {0.030f, 0.031f, 0.034f},1,    0.35f, 0.3f,  0.6f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"brushed steel", {0.48f, 0.48f, 0.49f},   1,    0.36f, 1.0f,  0,   {0, 0, 0},          T::Brushed,    0.2f, M::Always, false, false, false},
        {"brake disc",    {0.36f, 0.35f, 0.34f},   1,    0.32f, 1.0f,  0,   {0, 0, 0},          T::Brushed,    0.2f, M::Always, false, false, false},
        {"caliper",       {0.55f, 0.02f, 0.012f},  1,    0.40f, 0.0f,  0.6f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"tyre side",     {0.022f, 0.022f, 0.023f},1,    0.72f, 0.0f,  0,   {0, 0, 0},          T::RubberSide, 0.5f, M::Always, false, false, false},
        {"tyre tread",    {0.026f, 0.026f, 0.027f},1,    0.85f, 0.0f,  0,   {0, 0, 0},          T::Tread,      1.0f, M::Always, false, false, false},
        {"glass",         {0.55f, 0.62f, 0.60f},   0.42f,0.03f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"dark glass",    {0.010f, 0.012f, 0.013f},1,    0.10f, 0.0f,  1,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"lamp glass",    {0.80f, 0.84f, 0.86f},   0.14f,0.03f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"reflector",     {0.62f, 0.63f, 0.65f},   1,    0.16f, 1.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"head lamp",     {0.80f, 0.82f, 0.85f},   1,    0.25f, 0.0f,  0,   {5.0f, 5.2f, 5.6f}, T::None,       0.0f, M::Head,   false, false, false},
        {"brake lamp",    {0.42f, 0.008f, 0.006f}, 1,    0.22f, 0.0f,  1,   {3.2f, 0.05f, 0.03f},T::None,      0.0f, M::Brake,  false, false, false},
        {"red lamp glass",{0.16f, 0.004f, 0.004f}, 1,    0.12f, 0.0f,  1,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"amber lamp",    {0.60f, 0.20f, 0.01f},   1,    0.25f, 0.0f,  0.5f,{3.0f, 1.1f, 0.05f},T::None,       0.0f, M::Amber,  false, false, false},
        {"grille",        {0.020f, 0.020f, 0.021f},1,    0.50f, 0.0f,  0.2f,{0, 0, 0},          T::Grille,     1.0f, M::Always, false, false, false},
        {"plate",         {0.72f, 0.73f, 0.72f},   1,    0.40f, 0.0f,  0.3f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"interior",      {0.110f, 0.108f, 0.105f},1,    0.80f, 0.0f,  0,   {0, 0, 0},          T::Leather,    0.4f, M::Always, false, false, false},
        {"interior dark", {0.026f, 0.026f, 0.027f},1,    0.75f, 0.0f,  0,   {0, 0, 0},          T::Leather,    0.4f, M::Always, false, false, false},
        {"leather",       {0.230f, 0.075f, 0.032f},1,    0.55f, 0.0f,  0,   {0, 0, 0},          T::Leather,    0.6f, M::Always, false, false, false},
        {"underbody",     {0.012f, 0.012f, 0.012f},1,    0.90f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"wood",          {0.40f, 0.235f, 0.11f},  1,    0.72f, 0.0f,  0,   {0, 0, 0},          T::Wood,       0.8f, M::Always, false, false, false},
        {"wood end",      {0.33f, 0.19f, 0.09f},   1,    0.85f, 0.0f,  0,   {0, 0, 0},          T::WoodEnd,    0.8f, M::Always, false, false, false},
        {"steel",         {0.22f, 0.215f, 0.21f},  1,    0.48f, 0.9f,  0,   {0, 0, 0},          T::Rust,       0.4f, M::Always, false, false, false},
        {"blue paint",    {0.022f, 0.115f, 0.30f}, 1,    0.42f, 0.0f,  0.5f,{0, 0, 0},          T::Rust,       0.3f, M::Always, true,  false, false},
        {"white paint",   {0.68f, 0.68f, 0.66f},   1,    0.45f, 0.0f,  0.3f,{0, 0, 0},          T::Rust,       0.3f, M::Always, false, false, false},
        {"red paint",     {0.52f, 0.022f, 0.016f}, 1,    0.45f, 0.0f,  0.3f,{0, 0, 0},          T::Rust,       0.3f, M::Always, false, false, false},
        {"cone orange",   {0.78f, 0.13f, 0.012f},  1,    0.55f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"brick",         {0.27f, 0.088f, 0.052f}, 1,    0.90f, 0.0f,  0,   {0, 0, 0},          T::Brick,      0.8f, M::Always, false, false, false},
        {"concrete",      {0.27f, 0.262f, 0.245f},   1,    0.90f, 0.0f,  0,   {0, 0, 0},          T::Concrete,   0.7f, M::Always, false, false, false},
        {"stone",         {0.235f, 0.200f, 0.158f}, 1,    0.88f, 0.0f,  0,   {0, 0, 0},          T::Stone,      1.0f, M::Always, false, false, false},
        {"ball",          {0.70f, 0.70f, 0.70f},   1,    0.28f, 0.0f,  0.4f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"bark",          {0.150f, 0.100f, 0.065f},1,    0.92f, 0.0f,  0,   {0, 0, 0},          T::Bark,       1.0f, M::Always, false, false, false},
        {"leaves",        {0.095f, 0.190f, 0.030f},1,    0.90f, 0.0f,  0,   {0, 0, 0},          T::Leaves,     0.0f, M::Always, true,  true,  true},
        {"needles",       {0.036f, 0.085f, 0.030f},1,    0.90f, 0.0f,  0,   {0, 0, 0},          T::Needles,    0.0f, M::Always, true,  true,  true},
        {"grass",         {0.120f, 0.210f, 0.035f},1,    0.75f, 0.0f,  0,   {0, 0, 0},          T::Grass,      0.0f, M::Always, true,  true,  true},
        {"tree card",     {0.25f, 0.25f, 0.25f},   1,    0.85f, 0.0f,  0,   {0, 0, 0},          T::TreeCards,  0.0f, M::Always, false, true,  true},
        {"checker",       {0.60f, 0.60f, 0.60f},   1,    0.60f, 0.0f,  0,   {0, 0, 0},          T::Checker,    0.0f, M::Always, false, false, false},
        {"rope",          {0.38f, 0.27f, 0.14f},   1,    0.95f, 0.0f,  0,   {0, 0, 0},          T::Rope,       0.8f, M::Always, false, false, false},
        {"cloth",         {0.55f, 0.045f, 0.030f}, 1,    0.85f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, true,  false, true},
        {"lamp light",    {0.90f, 0.88f, 0.80f},   1,    0.40f, 0.0f,  0,   {4.0f, 3.6f, 2.8f}, T::None,       0.0f, M::Head,   false, false, false},
        {"ball red",      {0.62f, 0.030f, 0.022f}, 1,    0.28f, 0.0f,  0.4f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"ball blue",     {0.020f, 0.130f, 0.42f}, 1,    0.28f, 0.0f,  0.4f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"wood dark",     {0.22f, 0.125f, 0.058f}, 1,    0.78f, 0.0f,  0,   {0, 0, 0},          T::Wood,       0.9f, M::Always, false, false, false},
        {"wood grey",     {0.23f, 0.190f, 0.140f}, 1,    0.85f, 0.0f,  0,   {0, 0, 0},          T::Wood,       1.0f, M::Always, false, false, false},
        {"cardboard",     {0.36f, 0.215f, 0.105f}, 1,    0.93f, 0.0f,  0,   {0, 0, 0},          T::Concrete,   0.15f, M::Always, false, false, false},
        {"tape",          {0.20f, 0.120f, 0.048f}, 1,    0.25f, 0.0f,  0.4f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"ink",           {0.012f, 0.011f, 0.010f},1,    0.80f, 0.0f,  0,   {0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"olive paint",   {0.072f, 0.095f, 0.032f},1,    0.60f, 0.0f,  0.2f,{0, 0, 0},          T::Rust,       0.3f, M::Always, false, false, false},
        {"yellow paint",  {0.72f, 0.40f, 0.012f},  1,    0.45f, 0.0f,  0.3f,{0, 0, 0},          T::Rust,       0.3f, M::Always, false, false, false},
        {"rusty metal",   {0.19f, 0.085f, 0.040f}, 1,    0.82f, 0.35f, 0,   {0, 0, 0},          T::Rust,       0.8f, M::Always, false, false, false},
        {"blue plastic",  {0.012f, 0.075f, 0.29f}, 1,    0.35f, 0.0f,  0.3f,{0, 0, 0},          T::None,       0.0f, M::Always, false, false, false},
        {"ember",         {0.05f, 0.012f, 0.004f}, 1,    0.90f, 0.0f,  0,   {3.0f, 0.75f, 0.08f},T::Stone,     0.0f, M::Always, false, false, false},
    };
    return table[size_t(id < MaterialId::Count ? id : MaterialId::PlasticBlack)];
}

}  // namespace models
