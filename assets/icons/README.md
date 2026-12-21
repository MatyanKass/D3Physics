# rea-box palette icons

Original vector icons (100×100 SVG) for the materials and tools of the palette: each shows an
object that says what the material is (a sand heap with a shovel, a steel bar, a water drop, a
barrel of oil...) on the colour of its group: solids white, liquids and cold blue, fuel yellow,
fire and heat orange, powders green, gases pale blue, electrics grey-blue, machines steel,
nuclear green, tools dark grey.

`python3 make_icons.py` writes `svg/`, `png/` (128 px, needs `rsvg-convert`) and `atlas.png`.
The engine can load the SVGs at any size. Pixel icons drawn from the cells themselves are in
`view::materialIcon` (for a pixel-art palette); these are the illustrated ones.
