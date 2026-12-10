* nodisplay in the dynamic fit: no output, results unchanged and stored
do cscripts/nwsbm_testlib.do
local fail 0
local nets ""
forvalues t = 1/3 {
	sbmt_mknetv w`t', ref(dyn_u_T`t') n(60) dir(0)
	local nets "`nets' w`t'"
}
capture noisily quietly nwsbm `nets', dynamic blocks(2) seed(5) nodisplay
if _rc != 0 local fail = `fail' + 1
local icl1 = e(ICL)
tempfile nd
capture log close _nd
log using `nd', text name(_nd)
nwsbm `nets', dynamic blocks(2) seed(5) nodisplay
log close _nd
tempname fh
file open `fh' using `nd', read text
* lines starting with "> " are the wrapped continuation of a long log-file header line (long TMPDIR), not output
local nlines 0
file read `fh' line
while r(eof) == 0 {
	if trim(`"`macval(line)'"') != "" & !strpos(`"`macval(line)'"', "log") & !strpos(`"`macval(line)'"', "name:") & !strpos(`"`macval(line)'"', "opened on") & !strpos(`"`macval(line)'"', "closed on") & !strpos(`"`macval(line)'"', "-----") & substr(trim(`"`macval(line)'"'), 1, 1) != "." & substr(`"`macval(line)'"', 1, 2) != "> " local ++nlines
	file read `fh' line
}
file close `fh'
if `nlines' != 0 | missing(e(ICL)) | abs(e(ICL) - `icl1') > 1e-8 {
	di as error "nodisplay in the dynamic fit prints output or changes the result (`nlines' lines)"
	local fail = `fail' + 1
}
nwsbm `nets', dynamic blocks(2) seed(5)
if abs(e(ICL) - `icl1') > 1e-8 local fail = `fail' + 1
if `fail' == 0 di as result "PASS nodisplay in dynamic fits"
else exit 9
