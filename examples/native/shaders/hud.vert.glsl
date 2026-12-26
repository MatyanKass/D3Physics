precision highp float;
layout(location=0) in vec4 aPos; layout(location=1) in vec4 aBox; layout(location=2) in vec4 aCol;
uniform vec2 uWin; out vec2 vUv; flat out vec4 fBox; out vec4 vCol;
void main(){ vUv = aPos.zw; fBox = aBox; vCol = aCol; gl_Position = vec4(aPos.x / uWin.x * 2.0 - 1.0, 1.0 - aPos.y / uWin.y * 2.0, 0.0, 1.0); }
