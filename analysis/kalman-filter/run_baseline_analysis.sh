comment=$1

before="./output/baseline_($comment).root"
after="./output/baseline_($comment).new2.root"

# Before
echo ">>> Before"
./baseline.exe -i /w/hallb-scshelf2102/clas12/users/touchte/analysis/fix-baseline/rec_clas_022098.evio.00030.hipo -o $before

# After
echo ">>> After"
./baseline.exe -i /w/hallb-scshelf2102/clas12/users/touchte/analysis/fix-baseline/new2_rec_clas_022098.evio.00030.hipo -o $after


before_txt="$before.evts.txt"
after_txt="$after.evts.txt"
results_txt="./output/baseline_($comment).stats.txt"
# Stats
./set_operations $after_txt $before_txt $results_txt

