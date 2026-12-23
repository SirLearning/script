# Descriptive 32-line candidate sharing

This is an engineering sensitivity analysis of 32 selected LR/CL training
lines and 20 map-gated windows; it is not a population estimate, validated IBD,
ancestry, or whole-genome analysis. Seven B windows were considered originally;
7B failed the retained-marker spacing gate and was excluded. The 2A and 7D
windows carry introgression context, all samples have unassessed relationships,
and geographic/study groups are small and imbalanced. Season is not present in
the metadata. A caller's no-call is not proof of no sharing.

For each sample pair and window, the physical denominator is the **span from
the first to the last retained sampled marker**, not physical-base callability
or genome coverage. Marker counts are reported separately. Each sample is
complete homozygous at selected markers, but physical bases between them have
not been assessed. Candidates are individual-pair interval unions from
original UW IBDseq and official hap-IBD; the third series is their exact
same-pair, same-window physical intersection. No intervals bridge windows.
For A/B/D combined, calculate the mean candidate fraction within each SG,
then weight the three SG equally. The first-to-last sampled interval differs
across windows and the two callers use different internal filtering.

In these 32 lines, there are 120 LR–LR, 256 LR–CL and 120 CL–CL pairs. Their
unmasked mean fractions are respectively 0.00245/0.00579/0.02905 for IBDseq,
0.01496/0.01504/0.02969 for hap-IBD, and 0.00113/0.00313/0.01512 for the
exact caller intersection. These are descriptive candidate fractions of the
sampled interval span, not group-level biological conclusions. In 32
leave-one-accession runs the LR–CL fraction exceeded LR–LR in 32/32 IBDseq,
19/32 hap-IBD and 32/32 intersection runs; for 20 leave-one-window runs the
counts were 20/20, 11/20 and 20/20. CL–CL exceeded LR–CL in every such run
for each method. These leave-one-out results are dependence sensitivity
checks, not confidence intervals.

At the predeclared 0.05 equal-SG threshold, the IBDseq and hap-IBD graphs had
36 and 32 edges, respectively, with edge-set intersection/union 26/42
(Jaccard 0.619). The exact-intersection graph had 14 edges. Thresholds 0.01,
0.05 and 0.10 are engineering sensitivity settings, not significance levels.
Postprocessing a map sensitivity by masking physical intervals across >1 cM
adjacent-anchor jumps changed the original-versus-masked edge Jaccards to
0.850 for IBDseq, 0.879 for hap-IBD and 0.733 for exact intersection. This
does not rerun either caller or establish an alternate map. It removes some
sampled span in 19/20 windows, including 3.91 Mb of the 7.35 Mb 7D span, so
interpretation is strongly dependent on the mask and retained denominator.

The [window-level exposure and counts](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/pair_window.tsv),
[intersection/union denominators](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/consensus_pair_window.tsv),
[group summaries](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/group_summary.tsv),
[per-accession summaries](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/accession_summary.tsv),
[network sensitivity](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/network_comparison.tsv),
[leave-one-accession](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/drop_accession.tsv),
and [leave-one-window](/data/home/tusr1/01projects/vmap4/22popstruct.genome/51run_finescale_ibd_multichrom/ibd/region_sharing_v1/leave_window_out.tsv)
are available for review. The preregistration and all source hashes are in
`region_sharing_v1/preregistration.json`. Two tests checked all base
numerators and marker denominators against the independently produced pilot
table, mask monotonicity, overlap union and zero-denominator behavior.
