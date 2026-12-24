precision highp float;
in vec2 vUv; uniform sampler2D uTex;
void main(){ if (texture(uTex, vUv).a < 0.5) discard; }
