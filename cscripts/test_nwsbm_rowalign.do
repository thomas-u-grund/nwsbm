* Block labels are written to the rows of their nodes, also when the data have been sorted
do cscripts/nwsbm_testlib.do

capture program drop _sorted
program _sorted
	set seed 11
	generate double _u = runiform()
	sort _u
	drop _u
end

nwwebuse lazega, nwclear
nwsbm lazega_fr, blocks(3) seed(1) generate(blk)
sort _nwnode
rename blk refblk
tempfile ref
quietly save "`ref'"

nwwebuse lazega, nwclear
_sorted
nwsbm lazega_fr, blocks(3) seed(1) generate(blk)
sort _nwnode
quietly merge 1:1 _nwnode using "`ref'", keepusing(refblk) assert(match) nogenerate
assert blk == refblk
display "PASS generate() on sorted data"

nwwebuse lazega, nwclear
nwsbm lazega_fr, blocks(3) seed(1)
_sorted
nwsbm, generate(blk2)
sort _nwnode
quietly merge 1:1 _nwnode using "`ref'", keepusing(refblk) assert(match) nogenerate
assert blk2 == refblk
display "PASS replay generate() on sorted data"
nwwebuse florentine, nwclear
nwsbm flomarriage, blocks(2) seed(1)
_sorted
generate str20 lab = _nwnode
nwsbmplot, actorlabels(lab)
_nwsyntax flomarriage, max(1) other(o)
mata: st_local("first", `onetobj'->get_nodenames()[1])
assert _nwnode[1] == "`first'"
display "PASS nwsbmplot actorlabels() aligns the data"
