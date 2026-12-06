import JointRouteWords

namespace JointRoutes
open CubeGeometry

def catalogue : List Route := batch00 ++ batch01 ++ batch02 ++ batch03 ++ batch04 ++ batch05 ++ batch06 ++ batch07 ++ batch08 ++ batch09 ++ batch10 ++ batch11 ++ batch12 ++ batch13 ++ batch14 ++ batch15 ++ batch16 ++ batch17 ++ batch18 ++ batch19 ++ batch20 ++ batch21 ++ batch22 ++ batch23 ++ batch24 ++ batch25 ++ batch26 ++ batch27 ++ batch28 ++ batch29

theorem catalogue_valid : catalogue.all (valid anchor) = true := by
  simp only [catalogue, all_app, batch00_ok, batch01_ok, batch02_ok, batch03_ok, batch04_ok, batch05_ok, batch06_ok, batch07_ok, batch08_ok, batch09_ok, batch10_ok, batch11_ok, batch12_ok, batch13_ok, batch14_ok, batch15_ok, batch16_ok, batch17_ok, batch18_ok, batch19_ok, batch20_ok, batch21_ok, batch22_ok, batch23_ok, batch24_ok, batch25_ok, batch26_ok, batch27_ok, batch28_ok, batch29_ok, Bool.and_self]

theorem every_lift (r : Route) (hr : r ∈ catalogue) {C : Type}
    (paint : Sticker → C) {s : Sticker} (hs : s ∈ stickers) :
    paint (startAction anchor r s) = paint (endAction r s) :=
  forEveryResidual (List.all_eq_true.mp catalogue_valid r hr) paint hs

theorem route_count : catalogue.length = 117 := by decide

end JointRoutes
