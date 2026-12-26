precision highp float; precision highp sampler2D; precision highp sampler2DShadow;
const vec3 SUN = vec3(0.48029,0.72043,-0.50030);
vec3 turn(vec4 q, vec3 v){ vec3 t = 2.0 * cross(q.xyz, v); return v + q.w * t + cross(q.xyz, t); }
vec3 unturn(vec4 q, vec3 v){ return turn(vec4(-q.xyz, q.w), v); }
