for f in results/mrbayes/segment*.log; do
  n=$(basename "$f" .log)
  t=$(stat -f '%Sm' -t '%m/%d %H:%M' "$f")
  gen=$(grep -E '^ +[0-9]{4,} -- ' "$f" | tail -1 | awk '{print $1}')
  asdsf=$(grep 'Average standard deviation' "$f" | tail -1 | sed 's/.*frequencies[: =]*//')
  d=$(grep -c 'split frequencies =' "$f")
  printf '%-16s %s gen %-9s ASDSF %-10s %s\n' "$n" "$t" "${gen:-0}" "${asdsf:-none}" "$([ "$d" -gt 0 ] && echo done || echo running)"
done
echo
pgrep -lf 'segment[0-9]' | grep -v 'bash -c' || echo "nothing running"
