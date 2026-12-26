// How near the picture behind the spray is, 1 / m along the view, into the alpha of its copy: clear water may only show what
// lies behind it, and not the car in front of it.
#include "common.glsl"
uniform highp sampler2D uDepth; uniform vec4 uLens; in vec2 uv; out vec4 o; // near, far of the camera
void main(){ float z = texture(uDepth, uv).r * 2.0 - 1.0; o = vec4(0.0, 0.0, 0.0, (uLens.y + uLens.x - z * (uLens.y - uLens.x)) / (2.0 * uLens.x * uLens.y)); }
