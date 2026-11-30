set pagination off
set $prev = (double*)0
set $n = 0
break crucible::Spray::rates
commands
silent
if $prev != 0
  printf "  result: mass %.17g heat %.17g conductance %.17g surface %.17g stiffness %.17g tau %.17g Re %.17g spalding %.17g transfer %.17g Sh %.17g Nu %.17g Cd %.17g boiling %d clamped %d\n", $prev[0], $prev[1], $prev[2], $prev[3], $prev[4], $prev[5], $prev[6], $prev[7], $prev[8], $prev[9], $prev[10], $prev[11], *(char*)($prev+12), *((char*)($prev+12)+1)
end
set $prev = (double*)$rdi
set $n = $n + 1
set $P = (double*)$rdx
set $Gs = (double*)$rcx
printf "rates %d sret %p parcel %p: z %.17g r %.17g uz %.17g ur %.17g ut %.17g d %.17g t %.17g count %.17g shed %.17g rtTime %.17g distance %.17g injected %.17g eddyZ %.17g eddyR %.17g eddyT %.17g eddyTime %.17g cell %d injector %d phase %d\n", $n, $rdi, $rdx, $P[0], $P[1], $P[2], $P[3], $P[4], $P[5], $P[6], $P[7], $P[8], $P[9], $P[10], $P[11], $P[12], $P[13], $P[14], $P[15], *(int*)($P+17), *((int*)($P+17)+1), *((int*)($P+17)+2)
printf "  gas: t %.17g p %.17g rho %.17g uz %.17g ur %.17g ut %.17g y:", $Gs[0], $Gs[1], $Gs[2], $Gs[3], $Gs[4], $Gs[6]
set $Y = *(double**)($Gs+5)
set $k = 0
while $k < 12
  printf " %.17g", $Y[$k]
  set $k = $k + 1
end
printf "\n"
if $n >= 10
  detach
  quit
end
continue
end
continue
