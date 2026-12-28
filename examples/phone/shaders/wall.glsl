// The solid next to a drop (SprayDrop::wall, gap, face), as demo_drops packs it.
vec4 wallOf(vec4 c){ float s = sign(c.z), y2 = max(1.0 - c.x * c.x - c.y * c.y, 0.0); return vec4(c.x, s * sqrt(y2), c.y, abs(c.z) - 1.0); } // of aC, the solid next to it: normal and distance; aC.w: how far it reaches to the sides, 0: there is none
