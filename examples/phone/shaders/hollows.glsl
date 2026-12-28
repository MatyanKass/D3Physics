// Vessels: hollows with water of their own (demo_vessels). 5 of uVes for each: middle and floorX; turn; half size and floorZ;
// plane of its water; m^3 and foam. uIn: how many there are, and whose water is drawn now, -1: the pond, which is not drawn in them.
uniform vec4 uVes[20]; uniform highp ivec2 uIn;
bool inside(int i, vec3 p, out vec3 l){
  l = unturn(uVes[i * 5 + 1], p - uVes[i * 5].xyz); vec3 h = uVes[i * 5 + 2].xyz; float up = (l.y + h.y) / (2.0 * h.y);
  return up > 0.0 && up < 1.0 && abs(l.x) < h.x * mix(uVes[i * 5].w, 1.0, up) && abs(l.z) < h.z * mix(uVes[i * 5 + 2].w, 1.0, up);
}
bool hollow(vec3 p){ vec3 l; for (int i = 0; i < uIn.x; ++i) if (inside(i, p, l)) return true; return false; }
