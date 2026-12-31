# AcDesign: aircraft fuselage frames for FreeCAD

Python scripts that build fuselage contours, frames, battens and skins from text files (`*.csv`) and write them as FreeCAD macros. The geometry was traced over 3-view drawings.

```
MPLBACKEND=Agg python3 AcFreeCad.py              # Corben Super Ace: Corben_zy90.FCMacro
MPLBACKEND=Agg python3 leo_c301/LeoFreeCad.py    # LeO C.301: LeO_C301_01.FCMacro, contours, frames and battens
MPLBACKEND=Agg python3 leo_c301/LeoSurf.py       # LeO C.301: LeO_C301_01_surf.FCMacro, the same with the skin
MPLBACKEND=Agg python3 ar76/Ar76FreeCad.py       # Arado Ar 76: Ar76.FCMacro, contours, frames and cockpit opening
MPLBACKEND=Agg python3 ar76/Ar76Surf.py          # Arado Ar 76: Ar76_surf.FCMacro, the same with the skin and the tail surfaces
MPLBACKEND=Agg python3 ar76/Ar76Complete.py      # Arado Ar 76: Ar76_complete.FCMacro, the complete aircraft
MPLBACKEND=Agg python3 ar76/Ar76WingFabric.py    # the same with ribs, spars and sagging fabric: Ar76_complete_fabric.FCMacro
MPLBACKEND=Agg python3 stormyweather/StormyFreeCad.py    # yawl Stormy Weather: StormyWeather.FCMacro, contours and frames
MPLBACKEND=Agg python3 stormyweather/StormySurf.py       # Stormy Weather: StormyWeather_surf.FCMacro, the same with the skin of the hull, deck, cockpit and deck house
MPLBACKEND=Agg python3 Taylleur_of_Liverpool/TaylleurFreeCad.py    # ship Tayleur of Liverpool: Taylleur_of_Liverpool.FCMacro, contours and frames
MPLBACKEND=Agg python3 Taylleur_of_Liverpool/TaylleurSurf.py       # Tayleur: Taylleur_of_Liverpool_skin.FCMacro, the same with the skin of the hull, keel, rudder, decks and bulkheads
```

Needs numpy, scipy and matplotlib. The macros are written to the folder of the airplane, run them in FreeCAD (tested with 0.20.2). One unit of the drawing (pixel) becomes 1 mm (Ar 76: 6 mm, Stormy Weather: 12 mm, i.e. the real size), change `SCALE` at the top of the macro for another size.

`AcFrmCntr.py` (Corben), `corben/CorbenCntr.py` (Corben, complete fuselage), `leo_c301/LeoCntr.py` (LeO) and `ar76/Ar76Cntr.py` (Ar 76) plot the contours and frames to `*_cntr_plot.png` in the folder of the airplane.

Each airplane has its own folder with its input files, scripts, macros and drawings:

- `corben`: Corben Super Ace
- `leo_c301`: autogiro LeO C.301
- `ar76`: Arado Ar 76, contours, the frames at the 10 formers of the plan and the cockpit opening with its folding doors, the skin, the tail surfaces, the wing with its struts, the landing gear, propeller, windscreen and the cockpit
- `stormyweather`: yawl Stormy Weather, contours and the frames at the 13 stations of the lines drawing. `StormyCntr.py` plots them and the body plan. The stern is at x = 0. Circles (`fc`) and tangent arcs (`tc`) alternate in the frames, the curvature changes its direction at arcs like `tcrrl` and `tclrr`. The upper contour line `zu` (top of the bulwark) goes through the upper ends of the frames, in the side view of the drawing it is up to 2.7 units (32 mm) lower at frames 4 to 6. `StormySkin.py` calculates the skin of the hull with the transom and the rudder, `StormySurf.py` writes the macro with them. `StormyDeck.py` adds the deck with the cockpit, the deck house with its portholes, the skylights, the fore hatch, the winches, the capstan, the tiller, both masts with their booms and the cap rail, all dimensions are in the tables at its top. The deck lies 15 to 27 cm below `zu`, on the white line in the elevation, see `BULWARK`. The outline of the cap rail comes from the deck plan, its thickness is assumed. The camber of the deck, the depth of the cockpit, the wall thicknesses and the heights of the winches, of the tiller and of the extended sides of the deck house are not in the drawing, they are assumed
- `Taylleur_of_Liverpool`: iron ship Tayleur of Liverpool, contours and the frames at stations 2 to 22 of the lines drawing, one unit is 50 mm of the real ship. `TaylleurCntr.py` plots them and the body plan. The bow is at x = 0, z = 0 of the macro is the upper edge of the keel. Frame n of the CSV is station n+1, the macro names the frames after the stations (`st12_731.5`). The counter (station 22) follows the top view and the side view, in the body plan of the drawing it is up to 0.9 m narrower. `TaylleurSkin.py` interpolates the hull along waterlines from the stem through the frames to the stern. The skin reaches up to the rail of the side view, where most frames end 10 to 30 cm lower they are extended. `TaylleurDeck.py` adds the main deck at the height of the sheer moulding, the decks of forecastle and poop at the height of the rail of the waist, and three bulkheads. The thickness of the rudder and the camber of the decks (`CAMBER`) are assumed

The modules in the main folder (`Ac*.py`, `utilPY.py`) are used for all airplanes. For a new one create a folder, put the input file there and enter both in the `__main__` block of `AcFrmCntr.py` and `AcFreeCad.py`.

## Complete fuselage of the Corben Super Ace

`corben/CorbenSuperAce.FCMacro` is not generated, it holds all dimensions itself. Run it in FreeCAD: it builds the skin, bulkheads, stringers, spinner and windows in mm of the real aircraft (5640 mm from the spinner tip to the end of the rudder). The tables at its top are in pixels of the scanned drawing.

`corben/CorbenSuperAce.csv` has the same contours and bulkheads for the plot of `CorbenCntr.py`, one unit is 4 mm of the real aircraft. The macro does not read it, so a change to the CSV only changes the plot.

## Skin and cockpit of the Ar 76

`Ar76Skin.py` interpolates the shape of the cross sections between the formers and scales them to the contours `y`, `zu` and `zl`, so the skin follows the contours and the frames 1 to 10 of `ar76/Ar76.csv`. `Ar76Surf.py` writes the macro that puts surfaces through these sections and cuts out the cockpit.

The side view defines the opening: contour `zd` is the outline of the folding doors, `zu` passes through its first and last point. `Ar76Cockpit.py` puts both on the skin. The frames 11 and 12 in the cockpit are no formers of the plan, they were fitted to the skin. If the contours or the formers around them are changed they have to be adapted by hand.

## Fabric of the Ar 76

Behind frame 5 the fuselage is covered with fabric below the upper longeron. `Ar76Fabric.py` replaces the smooth skin there by ruled surfaces between the battens. These are the battens a, b and d of the plan, one without a letter on the lower side and one on the center line, 7 x 15 mm. Their outer edges lie on the outline of the plan, so the frames 5 to 10 are smaller by the height of the battens. The positions of the battens are at the top of the script.

## Tail surfaces of the Ar 76

The contours `zf` (fin), `zr` (rudder), `ts` (stabilizer) and `te` (elevator with trim tab, both the right half) in `ar76/Ar76.csv` are the outlines. `Ar76Tail.py` makes solids from them with a symmetric NACA section, the thickness is entered at its top. The plan shows the tailplane enlarged for the flying model, the contours follow its dashed line "scale profile".

## Complete Ar 76

`Ar76Complete.py` puts the wing, the struts, the landing gear, the propeller, the windscreen with the skylight, the headrest pad, the exhausts, the air intakes and the trough with the gun on the fuselage. The wing is the project `ar76` of [FreeCADwing](https://github.com/juergenhumt/FreeCADwing). Its directory has to be next to the one of AcDesign, or change `WING_DIR` in the script. The script only reads the files of the wing. Its profile is Goe 638, about 10% thick like the wing in the three-view drawings; the ribs of the plan are much thicker. The position of the wing and the ends of the struts are at the top of the script, in mm of the real aircraft, those of the landing gear in `Ar76Gear.py`, of propeller, windscreen, skylight and pad in `Ar76Details.py`, of exhausts, intakes, air outlets and gun in `Ar76Engine.py`. `Ar76Interior.py` adds the framework of the fuselage and the cockpit. The plan does not show them: the shapes follow photos of the Ar 68, sizes are typical ones and the positions of the tubes are guessed from the ends of the struts. To see the inside hide `Skin`. The ailerons are cut out of the wing here, FreeCADwing only cuts its ribs for them. The pitch of the propeller and its direction of rotation are assumed. The wheel pants and the exhaust shrouds are separate objects. Hide them for the versions without them.

`Ar76WingFabric.py` writes a second version, `Ar76_complete_fabric.FCMacro`. The fabric of its fuselage sags between the battens, up to 1.9 mm where they are bent at the frames, and the tail surfaces have fabric, ribs, spars and edges (`Ar76TailFabric.py`). The ribs of the tail are those of the plan, for the tailplane the dash-dotted ones inside of SCALE PROFILE. The fabric there sags by about 1 mm on the flat areas and up to 7.7 mm in the rounded tips. The wing has the ribs and spars of the FreeCADwing project, sheet on the nose back to the front spar and fabric behind it, which sags between the ribs. The depth is calculated from the curvature of the profile and the distance of the ribs, for the same tension in both directions: up to 3.0 mm. `FABRIC_SAG` at the top of the macro multiplies it (0 to 3, 0 = no sag). The covering of the ailerons does not sag. To see the inside hide `WingFabric_r` and `WingNose_r`, for the tail `FinFabric`, `RudderFabric`, `StabilizerFabric` and `ElevatorFabric`. The holes in the ribs are those of rib 5 of the plan.

The control surfaces can be turned: set `ELEVATOR_ANGLE`, `RUDDER_ANGLE` and `AILERON_ANGLE` at the top of `Ar76_complete.FCMacro` and run it in FreeCAD (`Ar76_surf.FCMacro` has the first two). Their front edges are rounded around the hinge lines. Up to 25 degrees, for the ailerons up to 20 degrees, nothing touches. The scripts write 0 for all angles, for other values change them in `Ar76Tail.py` and `Ar76Complete.py`.

## Input files

`;` separates items, `,` separates values in an item, `#` starts a comment line. Reading of frames stops at the first blank line. Angles are in degrees.

Contours: `dfCntr;<name>;<start>;<segment>;...` Each segment starts at the end of the one before it and normally continues its slope. `zu` and `zl` are the upper and lower line of the side view, `y` is the outline and `yc` the centre line of the top view.

- start: `x, yz, angle, dmy`, or `<contour>, <segment no.>, angle, dmy` to start at the end of a segment of another contour
- `x1, yz1, x2, yz2, ln`: line that continues the slope, only its length counts
- `0, 0, length, angle, d, ln`: line with an absolute angle
- `0, 0, r, 0, sweep, l|r, cr`: arc turning left or right

Frames: `No; 0, 0, x1, x2, ...; h, b; 1.0; <segments>; -1` The shape is drawn in a box of the height `h` and the width `b` and scaled to the contours at the stations `x1, x2, ...` The outline starts at the top on the centre line. Frames are numbered consecutively from 1. The flag at the end of a segment says whether `r` is scaled with `y`, `z` or not (`n`).

- `0, 0; y, z, ls, n`: line to the point `y, z`
- `r, 0; y, z, tc<seq>, <flag>`: arc to the point `y, z`. `<seq>` are the turning directions (`l`, `r`) of the segment before, the arc and the segment behind it, e.g. `tcrrr`. With `r` = 0 the arc ends vertically
- `r, 0; y, z, fc, <flag>`: circle with the centre `y, z`. Lines and arcs next to it are tangent to it, their `y, z` are not used if the circle is behind them
- `y, y; z, z1, sw<contour>` behind a segment: its end point (`fcsw<contour>`: the centre) takes its height from the contour

The contours `e1`, `e2` (inclined frames), `b0`, `b1`, .. and `s1`, `s2`, .. (battens) are only used for the LeO C.301, see the comments in `leo_c301/LeO_C301_01.csv` and `leo_c301/LeoBattens.py`.

## Reference drawings

The drawings are not part of this repository, because their copyright is not clarified. The scripts also run without them, the plots then have a white background. To see the drawing behind the contours, put your own copy into the folder of the airplane:

- `LeO_C-301-SNCASE-autogires_3v.png` (1419 x 1041 pixels): 3-view drawing of the LeO C.301 by Dr Dan Saranga, available at [the-blueprints.com](https://www.the-blueprints.com/blueprints/helicopters/helicopters-h-m/70469/view/leo-sncase_c-301_autogires/). `LeoCntr.py` makes `LeO_C301_ref.png` from it
- `Corben_Super_Ace.jpg` (1626 x 1126 pixels): drawing of the Corben Super Ace by Bud Atkinson from *American Modeler*, June 1967, available at [outerzone.co.uk](https://outerzone.co.uk/plan_details.asp?ID=849)
- `Corben_Super_Ace.pdf` (one page with a scan of 4242 x 3028 pixels): the same drawing for `CorbenCntr.py`, which makes `CorbenSuperAce_ref.png` from it. This needs Pillow and `pdfimages` (poppler-utils)
- `Ar-76_FSI-A4_oz7204_95p13percentSC.pdf` (one page with a scan of 6716 x 3939 pixels): plan of the Arado Ar 76 by Flying Scale Inc., 1991. `Ar76Cntr.py` makes `Ar76_ref.png` from it. This also needs Pillow and `pdfimages`
- `lines_StormyWeather.jpg` (3336 x 1662 pixels) and `ln_frames_StormyWeather_mk1.jpg` (771 x 800 pixels, keel up): lines drawing of Stormy Weather and its enlarged frames. `StormyCntr.py` makes `StormyWeather_ref.png` from the first one, this needs Pillow. The dimensions of the deck are measured in the deck plan and the sail plan of `ln_StormyWeather.jpg` (3883 x 5190 pixels), the scripts do not read it

If a downloaded drawing has another size or format, use graphics software to generate a picture with the file name and the size given above. The contours only lie on the drawing if its scale and position in the picture are right as well, so crop and scale it until they match in the plot.

## License

Copyright 2024-2026 Juergen Humt. AcDesign is free software under the GNU General Public License, version 3 or any later version, see `LICENSE`. This also covers the input files (`*.csv`) and the generated macros, as far as they are protected by copyright.
