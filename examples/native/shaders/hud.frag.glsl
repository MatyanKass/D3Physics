// a letter from the atlas, or a box with round corners and a thin light edge
precision highp float;
in vec2 vUv; flat in vec4 fBox; in vec4 vCol; uniform sampler2D uAtlas; out vec4 o;
void main(){
  if (fBox.z < 0.0) { o = vec4(vCol.rgb, vCol.a * texture(uAtlas, vUv).r); return; }
  vec2 q = abs(vUv) - fBox.xy + fBox.z; float d = length(max(q, 0.0)) + min(max(q.x, q.y), 0.0) - fBox.z;
  float in1 = clamp(0.5 - d, 0.0, 1.0), line = fBox.w > 0.0 ? clamp(0.5 + d + fBox.w, 0.0, 1.0) * 0.16 : 0.0;
  float a = vCol.a + line * (1.0 - vCol.a); o = vec4(mix(vCol.rgb, vec3(1.0), line / max(a, 0.001)), a * in1);
}
