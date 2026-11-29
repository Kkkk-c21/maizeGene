from pathlib import Path
from array import array
import json,hashlib,re,math,difflib
import numpy as np
ROOT=Path(r'D:\cyq\maizeGene\experiments\multi_trait_prediction_v1\kernel_development_INM_v1')
RUN=ROOT/'reproduction_20261125_v1'
def put(p,s):
    p.parent.mkdir(parents=True,exist_ok=True);b=s.encode('utf-8') if isinstance(s,str) else s
    if p.exists():
        if p.read_bytes()!=b:raise RuntimeError('Refuse overwrite '+str(p))
    else:p.write_bytes(b)
put(RUN/'audit/kernel_prepare_reproduction.py',Path(__file__).read_bytes())
seeds=(ROOT/'inputs/62kernel.txt').read_text(encoding='utf-8').splitlines();assert len(set(seeds))==len(seeds)==62
network=ROOT/'inputs/edge-slimio-lowconf.txt'
auditfile=RUN/'audit/network_schema_counts.json'
if not auditfile.exists():
    nodes={};neighbors={g:set() for g in seeds};keys=array('Q');weights=array('d');rows=0;neg=0;selfloops=0;otherids=set();layer_na=[0]*4;minw=math.inf;maxw=-math.inf
    with network.open(encoding='utf-8-sig') as f:
        header=f.readline().rstrip('\r\n').split('\t');assert header==['id1','id2','chia-pet','trans','ribo','ppi','TotalWeight-sum']
        for number,line in enumerate(f,2):
            parts=line.rstrip('\r\n').split('\t')
            if len(parts)!=7:raise ValueError(f'Unexpected field count at line{number}')
            a,b=parts[:2];w=float(parts[6]);assert math.isfinite(w)
            for j,val in enumerate(parts[2:6]):
                if val.lower()=='na':layer_na[j]+=1
                elif not math.isfinite(float(val)):raise ValueError(f'Nonfinite layer value at line{number}')
            for g in (a,b):
                if g not in nodes:nodes[g]=len(nodes)
                if not re.fullmatch(r'Zm00001d\d{6}',g):otherids.add(g)
            u=nodes[a];v=nodes[b];keys.append((min(u,v)<<32)|max(u,v));weights.append(w)
            if a in neighbors:neighbors[a].add(b)
            if b in neighbors:neighbors[b].add(a)
            neg+=w<0;selfloops+=a==b;minw=min(minw,w);maxw=max(maxw,w);rows+=1
            if rows%1000000==0:print(f'validated {rows} network rows',flush=True)
    k=np.frombuffer(keys,dtype=np.uint64);wt=np.frombuffer(weights,dtype=np.float64);order=np.argsort(k);sk=k[order];dup=sk[1:]==sk[:-1];duplicate_count=int(dup.sum())
    conflicts=int((np.abs(wt[order][1:][dup]-wt[order][:-1][dup])>1e-12).sum()) if duplicate_count else 0
    missing=[g for g in seeds if g not in nodes]
    audit={'status':'FULL_FILE_SCHEMA_VERIFIED','network':'GSE199932 slimio-lowconf','header':header,'edge_records':rows,'unique_undirected_edges':rows-duplicate_count,'duplicate_undirected_rows':duplicate_count,'conflicting_duplicate_weights':conflicts,'self_loops':selfloops,'nodes':len(nodes),'seed_total':62,'seed_covered':62-len(missing),'seed_missing':missing,'min_weight':minw,'max_weight':maxw,'negative_weight_rows':neg,'layer_na_counts':dict(zip(header[2:6],layer_na)),'non_AGPv4_ID_count':len(otherids),'non_AGPv4_ID_examples':sorted(otherids)[:20],'numeric_nonfinite_total_weight_cells':0}
    put(auditfile,json.dumps(audit,indent=2))
    put(RUN/'inputs/background_nodes.txt','\n'.join(nodes)+'\n')
    put(RUN/'inputs/seed_neighbors.json',json.dumps({g:sorted(neighbors[g]) for g in seeds}))
    if missing or conflicts:raise RuntimeError('Unresolved seed coverage or conflicting duplicated weights: paused after saving audit')
else:
    audit=json.loads(auditfile.read_text());assert not audit['seed_missing'] and not audit['conflicting_duplicate_weights']

# Original byte copies remain in original_section4; changes go only into this new version.
src=ROOT/'original_section4/code'
original=(src/'net-pavlue.pl').read_text(encoding='utf-8')
fixed=original.replace('use warnings;','use warnings;\nuse List::Util qw(shuffle);',1)
fixed=fixed.replace('my $inputfile=$ARGV[2];','''my $inputfile=$ARGV[2];
my $rngseed=defined($ARGV[3]) ? $ARGV[3] : 20261125;
my $network=defined($ARGV[4]) ? $ARGV[4] : 'edge-slimio-lowconf.txt';
my $nullfile=$ARGV[5];
srand($rngseed);
die "positive iteration/count required\\n" unless $knwongenenum>0 && $iteratenum>0;
open my $NULL,'>',$nullfile or die "Cannot write null output: $!";
print $NULL "iteration\\tweight\\tgene_ids\\n";''')
fixed=fixed.replace('open IN,"<edge-slimio-lowconf.txt";','open IN,"<",$network or die "Cannot open network: $!";')
fixed=fixed.replace('open IN,"<$inputfile";','open IN,"<",$inputfile or die "Cannot open seed file: $!";')
old='''\tmy @testarr=();
\tfor ($n=0;$n<$knwongenenum;$n++){
\t\t$testarr[$n]=int(rand($num));
\t}
\t$weight[$i]=&weightsum(@testarr);'''
new='''\tdie "Sample size exceeds background\\n" if $knwongenenum>$num;
\tmy @shuffled=shuffle(@allgene);
\tmy @testarr=@shuffled[0..$knwongenenum-1];
\t$weight[$i]=&weightsum(@testarr);
\tprint $NULL ($i+1)."\\t$weight[$i]\\t".join('|',@testarr)."\\n";'''
assert old in fixed;fixed=fixed.replace(old,new)
fixed=fixed.replace('my $trueweight=&weightsum(@truearr);','''close $NULL;
die "Expected62 seed IDs\\n" unless @truearr==$knwongenenum;
my %uniq; for my $id(@truearr){die "Duplicate or uncovered seed $id\\n" if $uniq{$id}++ || !exists($node{$id});}
my $trueweight=&weightsum(@truearr);''')
fixed=fixed.replace('$item > $trueweight','$item >= $trueweight')
fixed=fixed.replace('($n/$iteratenum)','(($n+1)/($iteratenum+1))')
fixed=fixed.replace('print "Pvalue: $rate\\n";','''print "Pvalue: $rate\\nObservedWeight: $trueweight\\nExceedancesIncludingTies: $n\\nIterations: $iteratenum\\nSeed: $rngseed\\nBackgroundNodes: $num\\n";''')
put(RUN/'corrected_code/net-pavlue.corrected.pl',fixed)
put(RUN/'diffs/net-pavlue.pl.diff',''.join(difflib.unified_diff(original.splitlines(True),fixed.splitlines(True),fromfile='original/net-pavlue.pl',tofile='corrected/net-pavlue.corrected.pl')))

original=(src/'net-direct.pl').read_text(encoding='utf-8')
fixed=original.replace('my $out=$ARGV[1];','my $out=$ARGV[1];\nmy $network=defined($ARGV[2]) ? $ARGV[2] : "edge-slimio-lowconf.txt";')
fixed=fixed.replace('open IN,"<$in";','open IN,"<",$in or die "Cannot open seeds: $!";').replace('open IN,"<edge-slimio-lowconf.txt";','open IN,"<",$network or die "Cannot open network: $!";').replace('open OUT,">$out";','open OUT,">",$out or die "Cannot write network: $!";')
put(RUN/'corrected_code/net-direct.corrected.pl',fixed)
put(RUN/'diffs/net-direct.pl.diff',''.join(difflib.unified_diff(original.splitlines(True),fixed.splitlines(True),fromfile='original/net-direct.pl',tofile='corrected/net-direct.corrected.pl')))

holdout=r'''use strict;
use warnings;
use List::Util qw(shuffle);
my ($seedfile,$network,$iterations,$rngseed,$outfile,$backgroundfile)=@ARGV;
die "usage: seeds network iterations rngseed output background\\n" unless defined $backgroundfile;
srand($rngseed);
open my $S,'<',$seedfile or die $!;
my (@genes,%known); while(<$S>){chomp;next if $_ eq '';die "Duplicate seed" if $known{$_}++;push @genes,$_;}close $S;
die "Need62 unique seeds" unless @genes==62;
my (%neighbor,%covered);
open my $N,'<',$network or die $!;
my $header=<$N>;
while(<$N>){chomp;my @a=split /\t/;die "Need7columns" unless @a==7;$covered{$a[0]}=1;$covered{$a[1]}=1;
 if(exists $known{$a[0]}){$neighbor{$a[0]}{$a[1]}=1;}
 if(exists $known{$a[1]}){$neighbor{$a[1]}{$a[0]}=1;}
}close $N;
for(@genes){die "Uncovered seed $_" unless $covered{$_};}
open my $B,'<',$backgroundfile or die $!;
my @background;while(<$B>){chomp;push @background,$_ unless exists $known{$_};}close $B;
die "Background too small" unless @background>=45;
open my $O,'>',$outfile or die $!;
print $O "repeat\thits\tn_test\trecall\tcontrol_hits\tcontrol_recall\ttrain_ids\ttest_ids\tcontrol_train_ids\n";
for my $r(1..$iterations){
 my @s=shuffle(@genes);my @train=@s[0..44];my @test=@s[45..61];my %train=map{$_=>1}@train;
 my @c=shuffle(@background);my @control=@c[0..44];my %control=map{$_=>1}@control;
 my($hits,$controlhits)=(0,0);
 for my $g(@test){my($a,$b)=(0,0);for my $h(keys %{$neighbor{$g} || {}}){$a=1 if exists $train{$h};$b=1 if exists $control{$h};}$hits+=$a;$controlhits+=$b;}
 print $O join("\t",$r,$hits,scalar(@test),$hits/scalar(@test),$controlhits,$controlhits/scalar(@test),join('|',@train),join('|',@test),join('|',@control))."\n";
}close $O;
print "Iterations: $iterations\nSeed: $rngseed\nCoveredSeeds: ".scalar(@genes)."\nControl: uniform_nonseed_network_nodes_not_verified_functionally_unrelated\n";
'''
# The raw string intentionally stores literal regex/backslash escapes as ordinary Perl source.
holdout=holdout.replace('split /\\t/','split /\t/')
put(RUN/'corrected_code/45+17test.corrected.pl',holdout)
original=(src/'45+17test.pl').read_text(encoding='utf-8')
put(RUN/'diffs/45+17test.pl.diff',''.join(difflib.unified_diff(original.splitlines(True),holdout.splitlines(True),fromfile='original/45+17test.pl',tofile='corrected/45+17test.corrected.pl')))
print(json.dumps(audit,indent=2),flush=True)
