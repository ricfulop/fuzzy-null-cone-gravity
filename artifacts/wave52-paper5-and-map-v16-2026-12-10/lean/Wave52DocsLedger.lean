namespace Wave52DocsLedger
def baseline : List Nat := [435, 7083, 43, 102, 87, 136, 174, 111, 66, 51]
def increments : List Nat := [91, 25, 30, 11, 20, 18, 20, 22, 29, 10, 98, 32, 15, 27, 46, 22]
def total : Nat := baseline.foldl (· + ·) 0 + increments.foldl (· + ·) 0
theorem baseline_total : baseline.foldl (· + ·) 0 = 8288 := by decide
theorem pr_count : increments.length = 16 := by decide
theorem increments_total : increments.foldl (· + ·) 0 = 516 := by decide
theorem campaign_total : total = 8804 := by decide
theorem through_pr_86 : baseline.foldl (· + ·) 0 + (increments.take 1).foldl (· + ·) 0 = 8379 := by decide
theorem through_pr_87 : baseline.foldl (· + ·) 0 + (increments.take 2).foldl (· + ·) 0 = 8404 := by decide
theorem through_pr_88 : baseline.foldl (· + ·) 0 + (increments.take 3).foldl (· + ·) 0 = 8434 := by decide
theorem through_pr_89 : baseline.foldl (· + ·) 0 + (increments.take 4).foldl (· + ·) 0 = 8445 := by decide
theorem through_pr_90 : baseline.foldl (· + ·) 0 + (increments.take 5).foldl (· + ·) 0 = 8465 := by decide
theorem through_pr_91 : baseline.foldl (· + ·) 0 + (increments.take 6).foldl (· + ·) 0 = 8483 := by decide
theorem through_pr_92 : baseline.foldl (· + ·) 0 + (increments.take 7).foldl (· + ·) 0 = 8503 := by decide
theorem through_pr_93 : baseline.foldl (· + ·) 0 + (increments.take 8).foldl (· + ·) 0 = 8525 := by decide
theorem through_pr_94 : baseline.foldl (· + ·) 0 + (increments.take 9).foldl (· + ·) 0 = 8554 := by decide
theorem through_pr_95 : baseline.foldl (· + ·) 0 + (increments.take 10).foldl (· + ·) 0 = 8564 := by decide
theorem through_pr_96 : baseline.foldl (· + ·) 0 + (increments.take 11).foldl (· + ·) 0 = 8662 := by decide
theorem through_pr_97 : baseline.foldl (· + ·) 0 + (increments.take 12).foldl (· + ·) 0 = 8694 := by decide
theorem through_pr_98 : baseline.foldl (· + ·) 0 + (increments.take 13).foldl (· + ·) 0 = 8709 := by decide
theorem through_pr_99 : baseline.foldl (· + ·) 0 + (increments.take 14).foldl (· + ·) 0 = 8736 := by decide
theorem through_pr_100 : baseline.foldl (· + ·) 0 + (increments.take 15).foldl (· + ·) 0 = 8782 := by decide
theorem through_pr_101 : baseline.foldl (· + ·) 0 + (increments.take 16).foldl (· + ·) 0 = 8804 := by decide
end Wave52DocsLedger
