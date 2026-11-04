#!/usr/bin/env Python3

# Justin S. Becker
# Filters A549 NanoMAP results for HERVK loci with LTR5_Hs promoters and classifies by HNF1 motif status

# HERVK loci with LTR5_Hs promoters classified by HNF1 motif status
intact_hnf1 = {'HERVK-int_Provirus_#6', 'HERVK-int_Provirus_#12', 'HERVK-int_Provirus_#18', 'HERVK-int_Provirus_#19', 'HERVK-int_Provirus_#22', 'HERVK-int_Provirus_#33', 'HERVK-int_Provirus_#46', 'HERVK-int_Provirus_#47', 'HERVK-int_Provirus_#55', 'HERVK-int_Provirus_#63'}
mutated_hnf1 = {'HERVK-int_Provirus_#7', 'HERVK-int_Provirus_#20', 'HERVK-int_Provirus_#45', 'HERVK-int_Provirus_#50', 'HERVK-int_Provirus_#62', 'HERVK-int_Provirus_#68', 'HERVK-int_Provirus_#75'}
deleted_hnf1 = {'HERVK-int_Provirus_#51', 'HERVK-int_Provirus_#53', 'HERVK-int_Provirus_#65', 'HERVK-int_Provirus_#72', 'HERVK-int_Provirus_#79'}

# Read master table for A549 data
f = open('data/A549_MultiModal_Master_Summary_3495profiledERVs.txt')
lines = f.readlines()
f.close()

# Store data for HERVK LTR5_Hs promoters
ltr5hs_accessibility = dict()
for line in lines[1:]:
	t = line.rstrip('\n').split('\t')
	erv, ltr, accessibility = t[0], t[5], float(t[6])
	if erv.startswith('HERVK-int_Provirus_#') and ltr == 'LTR5_Hs':
		ltr5hs_accessibility[erv] = accessibility

print('\nNumber of LTR5_Hs promoters with data: ' + str(len(ltr5hs_accessibility)))

# Sort data by descending accessibility
ltr5hs_accessibility = sorted(ltr5hs_accessibility.items(), key=lambda x: x[1], reverse=True)
		
# Write accessibility values to output file, grouping HERVK-LTR5Hs promoters based on HNF1 motif status
output_file = 'HERVKs.With5pLTR5Hs.A549_nanoMAP_results.ByHNF1motifStatus.V2quantifications.txt'
output = open(output_file, 'w')
w = output.write('ERV\tA549_Accessibility\n') 
w = output.write('Intact_HNF1_motifs\n')
for erv, accessibility in ltr5hs_accessibility:
	if erv in intact_hnf1:
		w = output.write(erv + '\t' + str(accessibility) + '\n')
		
w = output.write('Mutated_HNF1_motifs\n')
for erv, accessibility in ltr5hs_accessibility:
	if erv in mutated_hnf1:
		w = output.write(erv + '\t' + str(accessibility) + '\n')

w = output.write('Deleted_HNF1_motifs\n')
for erv, accessibility in ltr5hs_accessibility:
	if erv in deleted_hnf1:
		w = output.write(erv + '\t' + str(accessibility) + '\n')

w = output.write('Other_HERVK_LTR5Hs_promoters\n')
for erv, accessibility in ltr5hs_accessibility:
	if erv not in intact_hnf1.union(mutated_hnf1).union(deleted_hnf1):
		w = output.write(erv + '\t' + str(accessibility) + '\n')

output.close()
print('\nWrote file: ' + output_file + '\n')
