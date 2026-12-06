import JunctionGeometry

namespace Junction
open CubeGeometry

-- side_00  (edge, centre) = (213791, 9096)
def w00 : Witness := ⟨[0, 4, 17, 25, 4, 19, 7, 11, 15, 13, 25, 22, 0, 15, 19, 22], [], [3, 15, 1, 8, 25, 19, 8, 9, 22, 7, 15, 11, 22, 25], [13, 4, 9, 7, 13, 1, 16, 0, 4, 2, 8, 4, 9, 7, 12, 15, 10, 14, 6, 0, 4, 2], [], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w00_ok : valid w00 = true := by decide

-- side_01  (edge, centre) = (216308, 19008)
def w01 : Witness := ⟨[0, 4, 22, 6, 2, 10, 4, 25, 19, 6, 11, 4, 22, 25, 11, 22], [], [3, 0, 22, 0, 17, 22, 9, 17, 22, 11, 8, 25, 2, 25], [2, 13, 11, 16, 11, 4, 2, 13, 16, 14, 6, 9, 14, 16, 4, 16, 10, 12, 2, 17], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w01_ok : valid w01 = true := by decide

-- side_02  (edge, centre) = (455714, 8928)
def w02 : Witness := ⟨[0, 4, 13, 7, 10, 22, 0, 6, 22, 16, 2, 22, 9, 6, 10, 22], [], [3, 11, 13, 2, 22, 11, 13, 6, 4, 22, 7, 17, 2, 22], [16, 10, 16, 0, 13, 10, 7, 11, 16, 4, 15, 1, 4, 7, 14, 17, 6, 11, 6, 4, 6, 1], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w02_ok : valid w02 = true := by decide

-- side_03  (edge, centre) = (1947948, 19126)
def w03 : Witness := ⟨[0, 9, 22, 2, 8, 22, 1, 4, 0, 17, 22, 8, 4, 15, 11, 22], [], [3, 16, 13, 8, 22, 6, 0, 22, 19, 16, 2, 8, 25, 19], [2, 16, 4, 2, 13, 16, 2, 7, 10, 16, 12, 10, 2, 4, 15, 4, 1, 13, 15, 0, 5], [], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w03_ok : valid w03 = true := by decide

-- side_04  (edge, centre) = (2292618, 1895)
def w04 : Witness := ⟨[0, 4, 7, 4, 17, 13, 11, 19, 6, 19, 15, 25, 11, 17, 19, 25], [], [3, 16, 0, 13, 9, 25, 4, 6, 22, 1, 17, 0, 19, 25], [4, 16, 9, 16, 10, 4, 11, 7, 9, 16, 14, 10, 1, 8, 3, 1, 15, 4, 0, 17, 8, 5], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w04_ok : valid w04 = true := by decide

-- side_05  (edge, centre) = (2723757, 22464)
def w05 : Witness := ⟨[0, 6, 13, 19, 15, 22, 16, 2, 19, 13, 15, 19, 22, 8, 2, 22], [], [3, 13, 10, 16, 25, 22, 17, 2, 22, 10, 6, 0, 25, 22], [7, 13, 16, 13, 9, 16, 10, 4, 16, 2, 17, 0, 14, 0, 4, 1, 15, 0, 6, 11, 4], [0, 0], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w05_ok : valid w05 = true := by decide

-- side_06  (edge, centre) = (2776818, 22296)
def w06 : Witness := ⟨[0, 4, 22, 16, 1, 7, 19, 8, 2, 19, 6, 25, 19, 8, 2, 25], [], [5, 2, 10, 22, 8, 9, 19, 17, 22, 15, 13, 2, 25, 19], [16, 4, 10, 4, 7, 1, 4, 11, 4, 0, 5, 1, 4, 8, 4, 17, 11, 4, 8, 9, 2], [0, 0], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w06_ok : valid w06 = true := by decide

-- side_07  (edge, centre) = (2845071, 18792)
def w07 : Witness := ⟨[0, 6, 4, 15, 25, 13, 2, 8, 22, 25, 9, 17, 19, 6, 19, 22], [], [3, 17, 22, 6, 11, 6, 19, 25, 1, 15, 19, 6, 0, 22], [16, 9, 4, 11, 1, 7, 9, 7, 13, 4, 6, 5, 16, 3, 6, 10, 16, 7, 14, 8, 2], [0, 0, 1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w07_ok : valid w07 = true := by decide

-- side_08  (edge, centre) = (2846499, 11182)
def w08 : Witness := ⟨[0, 9, 13, 11, 25, 0, 19, 13, 6, 25, 19, 6, 0, 25, 4, 19], [], [5, 19, 17, 22, 1, 25, 0, 25, 4, 7, 17, 0, 25, 19], [10, 7, 10, 16, 0, 7, 13, 2, 4, 1, 17, 1, 12, 1, 14, 11, 7, 10, 12, 2], [0, 0], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w08_ok : valid w08 = true := by decide

-- side_09  (edge, centre) = (231826, 19198)
def w09 : Witness := ⟨[0, 8, 22, 10, 25, 2, 22, 7, 15, 9, 4, 1, 22, 6, 22, 25], [], [14, 8, 22, 1, 16, 11, 8, 25, 9, 25, 9, 19, 6, 19], [7, 4, 7, 2, 13, 16, 11, 2, 4, 16, 5, 10, 2, 4, 11, 4, 8, 13, 11, 3], [], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w09_ok : valid w09 = true := by decide

-- side_10  (edge, centre) = (1869833, 11160)
def w10 : Witness := ⟨[0, 6, 16, 10, 13, 25, 2, 19, 17, 25, 19, 7, 2, 15, 25, 19], [], [12, 1, 8, 16, 11, 19, 22, 11, 22, 8, 19, 17, 0, 22], [9, 1, 13, 11, 16, 10, 7, 0, 13, 6, 10, 4, 9, 4, 8, 9, 12, 11, 8, 2], [], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w10_ok : valid w10 = true := by decide

-- side_11  (edge, centre) = (2068711, 11447)
def w11 : Witness := ⟨[0, 17, 22, 11, 4, 0, 17, 22, 16, 2, 25, 2, 4, 17, 22, 25], [], [14, 7, 17, 13, 19, 25, 2, 22, 7, 2, 17, 22, 6, 19], [7, 9, 4, 11, 4, 0, 13, 7, 10, 12, 17, 0, 12, 8, 9, 13, 15, 7, 14, 5], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w11_ok : valid w11 = true := by decide

-- side_12  (edge, centre) = (2431483, 19008)
def w12 : Witness := ⟨[0, 4, 22, 7, 13, 25, 10, 15, 19, 8, 4, 0, 22, 0, 25, 22], [], [12, 4, 2, 6, 25, 11, 16, 19, 8, 19, 25, 2, 6, 22], [13, 10, 13, 4, 11, 7, 4, 2, 7, 9, 12, 17, 11, 13, 17, 7, 13, 6, 0, 8], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w12_ok : valid w12 = true := by decide

-- side_13  (edge, centre) = (2552753, 28318)
def w13 : Witness := ⟨[0, 6, 10, 7, 13, 22, 10, 6, 19, 16, 1, 9, 25, 11, 6, 19], [], [12, 15, 11, 22, 19, 4, 15, 25, 19, 8, 10, 22, 9, 25], [4, 0, 13, 2, 16, 0, 13, 16, 0, 16, 6, 10, 4, 9, 1, 16, 8, 10, 14, 11, 2], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w13_ok : valid w13 = true := by decide

-- side_14  (edge, centre) = (2696753, 8712)
def w14 : Witness := ⟨[0, 4, 17, 19, 25, 13, 9, 22, 8, 0, 25, 22, 2, 6, 13, 19], [], [12, 6, 0, 19, 25, 11, 25, 4, 8, 4, 9, 19, 17, 22], [4, 9, 7, 10, 4, 9, 13, 16, 11, 13, 8, 12, 10, 17, 4, 8, 4, 9, 7, 10, 4], [], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w14_ok : valid w14 = true := by decide

-- side_15  (edge, centre) = (2697080, 841)
def w15 : Witness := ⟨[0, 6, 22, 2, 15, 2, 4, 7, 22, 7, 2, 19, 15, 1, 25, 19], [], [12, 11, 22, 2, 22, 17, 25, 9, 6, 16, 22, 2, 22, 25], [16, 0, 16, 1, 16, 2, 4, 2, 13, 11, 14, 16, 0, 6, 14, 16, 14, 8, 12, 15, 8, 2], [], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w15_ok : valid w15 = true := by decide

-- side_16  (edge, centre) = (2716280, 23760)
def w16 : Witness := ⟨[0, 6, 15, 11, 22, 8, 11, 4, 6, 15, 13, 19, 8, 11, 25, 19], [], [14, 2, 4, 6, 19, 17, 0, 7, 22, 0, 15, 0, 22, 19], [10, 7, 11, 13, 2, 4, 16, 13, 9, 7, 12, 15, 12, 4, 10, 6, 9, 13, 3, 1, 5], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w16_ok : valid w16 = true := by decide

-- side_17  (edge, centre) = (2716883, 8734)
def w17 : Witness := ⟨[0, 8, 9, 22, 10, 13, 7, 17, 22, 0, 17, 10, 22, 0, 8, 22], [], [14, 19, 15, 25, 9, 7, 4, 22, 17, 25, 19, 4, 0, 22], [4, 16, 9, 1, 16, 11, 4, 16, 13, 4, 15, 2, 13, 15, 8, 1, 17, 1, 12, 9, 4], [1, 1], 17, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w17_ok : valid w17 = true := by decide

-- weighted_Rw  (edge, centre) = (1975069, 11160)
def w18 : Witness := ⟨[0, 9, 17, 22, 8, 17, 2, 8, 22, 7, 2, 9, 22, 6, 0, 22], [], [25, 13, 2, 8, 15, 22, 0, 8, 25, 22, 14, 6, 9, 0, 22], [9, 13, 9, 13, 16, 11, 13, 16, 11, 0, 14, 1, 13, 11, 6, 10, 16, 3, 2, 16], [0, 0], 17, 52⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w18_ok : valid w18 = true := by decide

-- published_pre_0  (edge, centre) = (3543833, 18814)
def w19 : Witness := ⟨[0, 8, 22, 17, 4, 22, 1, 8, 25, 4, 0, 22, 8, 25, 11, 22], [12], [0, 9, 15, 25, 22, 6, 13, 9, 22, 6, 11, 22, 2, 25], [7, 11, 2, 16, 13, 16, 11, 7, 10, 16, 8, 14, 11, 16, 6, 2, 4, 1, 17, 6, 1], [0, 0], 16, 50⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w19_ok : valid w19 = true := by decide

-- published_pre_1  (edge, centre) = (2300750, 11232)
def w20 : Witness := ⟨[0, 8, 4, 19, 8, 9, 16, 4, 19, 22, 11, 22, 2, 22, 17, 19], [5], [0, 13, 25, 9, 15, 25, 0, 19, 13, 22, 17, 25, 19, 6, 22], [11, 4, 1, 7, 2, 16, 9, 13, 10, 16, 5, 8, 5, 17, 10, 6, 3, 8, 13, 1, 4], [0, 0], 16, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w20_ok : valid w20 = true := by decide

-- published_pre_2  (edge, centre) = (4883409, 24880)
def w21 : Witness := ⟨[0, 6, 15, 19, 17, 22, 9, 4, 19, 6, 1, 16, 25, 0, 22, 19], [26], [19, 8, 19, 24, 2, 8, 22, 2, 25, 4, 17, 19, 4, 0, 22], [0, 4, 1, 13, 9, 4, 11, 13, 10, 6, 2, 4, 1, 4, 16, 11, 15, 1], [1, 1], 16, 51⟩
set_option maxRecDepth 30000 in
set_option maxHeartbeats 8000000 in
theorem w21_ok : valid w21 = true := by decide

def catalogue : List Witness := [w00, w01, w02, w03, w04, w05, w06, w07, w08, w09, w10, w11, w12, w13, w14, w15, w16, w17, w18, w19, w20, w21]

theorem catalogue_valid {r : Witness} (hr : r ∈ catalogue) : valid r = true := by
  simp only [catalogue, List.mem_cons] at hr
  rcases hr with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | h
  · exact w00_ok
  · exact w01_ok
  · exact w02_ok
  · exact w03_ok
  · exact w04_ok
  · exact w05_ok
  · exact w06_ok
  · exact w07_ok
  · exact w08_ok
  · exact w09_ok
  · exact w10_ok
  · exact w11_ok
  · exact w12_ok
  · exact w13_ok
  · exact w14_ok
  · exact w15_ok
  · exact w16_ok
  · exact w17_ok
  · exact w18_ok
  · exact w19_ok
  · exact w20_ok
  · exact w21_ok
  · cases h

theorem catalogue_lift {r : Witness} (hr : r ∈ catalogue) {P : Type}
    (palette : Sticker → P) {s : Sticker} (hs : s ∈ stickers) :
    palette (lhs r s) = palette (rhs r s) := lift (catalogue_valid hr) palette hs

end Junction
