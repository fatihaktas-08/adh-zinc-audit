import sys, json, copy, docx
sys.path.insert(0,'.')
from docxlib import *
from docx.text.paragraph import Paragraph
from docx.table import Table
SRC='/mnt/user-data/uploads/Acta Crystallographica Section D/ESM_1_source.docx'
X=json.load(open('/home/claude/rev/xtal.json')); N=json.load(open('/home/claude/rev/si_new.json')); P=json.load(open('/home/claude/rev/pocket.json'))
def build(path, mark):
    d=docx.Document(SRC); body=d.element.body
    E=[el for el in body.iterchildren() if el.tag!=qn('w:sectPr')]
    def par(i): return Paragraph(E[i],d)
    def settext(i,text,hl=True):
        p=par(i)
        for r in list(p.runs): r._r.getparent().remove(r._r)
        add_runs(p,text,hl=mark and hl)
    def make_p(text,style='Normal',align='j',hl=True,size=None):
        p=para(d,text,style=style,align=align,hl=mark and hl,size=size); el=p._p; body.remove(el); return el
    def make_cap(text):
        el=make_p(text,style='Caption',align='l'); Paragraph(el,d).paragraph_format.keep_with_next=True; return el
    def make_t(h,rows,w,size=8.5):
        t=table(d,h,rows,w,hl=mark,size=size); el=t._tbl; body.remove(el); return el
    def after(anchor,els):
        for el in reversed(els): anchor.addnext(el)
    # header
    settext(0,'Supplementary information',False)
    settext(2,'Protein Science',False)
    settext(1,'Catalytic zinc distortion in class I alcohol dehydrogenase structures is associated with the fourth ligand: an archive audit with crystal-matched NADH complexes')
    settext(7,'This supplementary information documents the contact-count definitions, every targeted NADH comparison, chain-level geometry and the sensitivity analyses for the 117-entry accession-linked coordinate snapshot retrieved on 12 November 2026. Counts refer to modeled contacts. Neither the contact number nor the generic tetrahedral reference establishes a chemical coordination state. Scripts, inputs and outputs for every table are in the Zenodo analysis archive described at the end of this document.')
    settext(12,'Primary N/O and S cutoffs are 2.6 and 2.8 Å; strict values are 2.4 and 2.6 Å; relaxed values are 2.8 and 3.0 Å. Sensitive means a different strict versus relaxed count. Filtered means that both conditions held together: resolution ≤2.0 Å and zinc occupancy ≥0.50. All contact counts were recalculated in the filtered subset at all three cutoffs. Contacts may include mutually exclusive or chemically nonbonding atoms. Atom-level donor accounting is in Table S20.')
    # S3 header delta labels
    t3=Table(E[20],d)
    for ci,lab in ((5,'Δ (A)'),(6,'Δ (B)')):
        c=t3.cell(0,ci); p=c.paragraphs[0]
        for r in list(p.runs): r._r.getparent().remove(r._r)
        add_runs(p,lab,hl=False,size=9,bold=True)
    settext(22,'All values are degrees. Oxygen denotes the modeled water oxygen in 8G41 (HOH 548 in chain A and HOH 590 in chain B) or the N-cyclohexylformamide carbonyl oxygen (CXF O9) in 8G39. The solvent oxygen coordinates do not distinguish water from hydroxide. Δ is 8G39 minus 8G41 for the same chain label. The two models share the P1 cell origin and orientation, so chain labels refer to the same lattice positions (Table S3b). All six angles share atom positions. Two angle changes reverse sign between chains, and the observed differences cannot isolate ligand effects from packing or refinement.')
    mc=X['mc']
    ang=['Cys174 / Cys46','Cys174 / His67','Cys174 / Oxygen','Cys46 / His67','Cys46 / Oxygen','His67 / Oxygen']
    sw={'Cys174 / Cys46':('+3.05','+2.58'),'Cys174 / His67':('−2.92','−1.63'),'Cys174 / Oxygen':('−6.32','−0.34'),'Cys46 / His67':('+2.37','+1.01'),'Cys46 / Oxygen':('+0.69','+2.43'),'His67 / Oxygen':('+1.94','−6.99'),'RMSD':('+0.97','+2.09')}
    rows=[]
    for a in ang+['RMSD']:
        v=mc[a]
        rows.append([a if a!='RMSD' else 'Catalytic angular RMSD', f"{v['A']['delta']:+.2f} ± {v['A']['sd_delta']:.2f}", f"{v['B']['delta']:+.2f} ± {v['B']['sd_delta']:.2f}", sw[a][0], sw[a][1]])
    els=[make_cap('Table S3b. Chain-mapping sensitivity and approximate uncertainty of the H51Q changes.'),
         make_t(['Quantity','Δ A→A ± s.u.','Δ B→B ± s.u.','Δ swapped, 8G39 B − 8G41 A','Δ swapped, 8G39 A − 8G41 B'],rows,[4.2,2.8,2.8,3.4,3.4]),
         make_p('All values are degrees. The first two columns use the deposited mapping and give the median and standard deviation of 20 000 Monte Carlo draws. Each Cartesian coordinate of every atom received independent Gaussian noise with σ = DPI × (B/⟨B⟩)^1/2^ (Table S24), so the values depend on this error model and ignore correlations and restraints. Swapping the chain assignment pairs molecules from different lattice positions and tests whether a change depends on which chains are compared. The last two columns swap the chain assignment of 8G39. Without superposition, the Cα atoms of 8G39 lie 0.32 Å (r.m.s.) from 8G41 under the deposited mapping and 55.94 Å under the swapped mapping. After optimal superposition of the dimers the values are 0.10 and 0.18 Å. The deposited mapping therefore pairs molecules at the same lattice position. The Monte Carlo medians can differ from the deterministic values in Table S3 by up to 0.1°.',size=None)]
    after(E[22],els)
    # S5
    t5=Table(E[32],d)
    for ci,lab in ((5,'Entries (paired)'),(6,'Constructs (paired)')):
        c=t5.cell(0,ci); p=c.paragraphs[0]
        for r in list(p.runs): r._r.getparent().remove(r._r)
        add_runs(p,lab,hl=mark,size=9,bold=True)
    settext(34,'All site rows include eligible observations even when their chain lacks an eligible partner site. Paired site rows belong only to chains with both catalytic and structural sites, and the Entries and Constructs columns count paired rows. At the final stage, 374 rows consist of 365 paired rows and 9 unpaired rows. The 365 paired rows represent 176 chains (352 site instances) plus 13 additional conformer rows. Occupancy and external-contact filters remove no further rows. The sole symmetry flag, 7ADH chain A structural zinc, was excluded earlier; no interchain candidate was flagged. By species, the 13 human entries (2 ADH1A, 9 ADH1B, 2 ADH1C) pass the contact and occupancy steps. The resolution filter removes nine of them: both ADH1A entries (1HSO, 2.5 Å; 1U3T, 2.49 Å) and seven ADH1B entries at 2.2–3.2 Å. The final 80 entries are 76 horse entries (31 constructs, 168 chains) and four human entries (1HT0, 1U3U, 1U3V and 1U3W; two constructs, eight chains). Two of the four human entries come from one source study (Table S7b).')
    # S7a add column note
    settext(47,E and par(47).text + ' All eight unresolved entries carry N-cyclohexylformamide (CXF) as the fourth catalytic donor. CXF complexes with resolved sources gave similar differences: 7RM6 6.67°, 7UQ9 6.35° and 8G39 5.78°. The resolved–unresolved contrast therefore overlaps with the ligand-class effect in Table 2 of the main text.')
    settext(52,par(52).text+' The 67 entries retained here are the same 67 entries retained when full donor occupancy is required (Table S19).')
    # S9a pipes
    t9=Table(E[59],d)
    for row in t9.rows[1:]:
        for ci in (2,3):
            c=row.cells[ci]; txt=c.text
            if '|' in txt:
                new=', '.join(sorted(set(txt.split('|'))))
                p=c.paragraphs[0]
                for r in list(p.runs): r._r.getparent().remove(r._r)
                add_runs(p,new,hl=mark,size=9)
    settext(64,'There are 210 unordered pairs: 38 binary–candidate, 171 candidate–candidate and one binary–binary pair. Twenty-two pairs share the exact sequence. All passing pairs also share the reported space group. Both H51Q entries are P1, with cells 44.06, 51.32, 92.75 Å, 91.90, 103.08, 109.89° (8G41) and 44.08, 50.92, 92.74 Å, 92.10, 102.95, 109.68° (8G39). The largest edge difference is in b: 100 × 0.40/51.12 = 0.7825%. The largest angle difference is 0.21° (γ). The pair passes 1%/1° and fails 0.5%/0.5° on the edge criterion only. Niggli reduction (Křivý & Gruber, 1976) left all 21 cells unchanged and gave identical counts at every tolerance. The other passing pairs compare two ligand-bearing candidates. Classification is based on deposited annotations and contacts, with literature confirmation of the two solvent-oxygen references; it is not a complete chemical-state audit. The 210-row file retains exact numerical differences and reasons for failure at each tolerance.')
    SQ={r[0]:r for r in json.load(open('/home/claude/rev/s9c_seq.json'))}
    rows9c=[['12EV','H51E','1.55','7 Oct 2026','Not yet in UniProt P00327 record',SQ['12EV'][5]+' ('+SQ['12EV'][7]+')','Unchanged'],
            ['12EW','S48T/T178S','1.77','7 Oct 2026','Not yet in UniProt P00327 record',SQ['12EW'][5]+' ('+SQ['12EW'][7]+')','Unchanged'],
            ['12IQ','T178S','1.62','18 Nov 2026','Released after the 12 Nov 2026 snapshot',SQ['12IQ'][5]+' ('+SQ['12IQ'][7]+')','Unchanged']]
    els=[make_cap('Table S9c. Equine NADH–CXF complexes deposited in 2026 and outside the dated cohort.'),
         make_t(['PDB','Variant','Resolution (Å)','PDB release','Reason outside cohort','Closest cohort sequence (difference)','Effect on pass counts'],rows9c,[1.2,2.0,1.6,1.9,3.4,3.2,1.9],size=8),
         make_p('Release dates, sequences and unit cells were taken from the RCSB PDB entry records on 6 December 2026. The UniProt P00327 record used for the cohort (entry version 184, last annotation 4 November 2026) did not list 12EV or 12EW, and 12IQ was released after the snapshot. Full deposited polymer sequences (377 residues, including the GAG extension) were compared with all 21 NAI cohort sequences and all 117 archive sequences by exact string identity and SHA-256 hash, as in the main screen. None matched; each differs by one substitution from its closest cohort sequence. Each entry would therefore enter as a ligand-bearing candidate without an exact-sequence partner. 12IQ is shown as a later-date sensitivity entry and is not added to the 117-entry archive.')]
    after(E[64],els)
    # S10 floats
    t10=Table(E[67],d)
    for row in t10.rows[1:]:
        c=row.cells[3]; txt=c.text
        try: new=f"{float(txt):.2f}"
        except: continue
        if new!=txt:
            p=c.paragraphs[0]
            for r in list(p.runs): r._r.getparent().remove(r._r)
            add_runs(p,new,hl=mark,size=9)
    # S11 replace paragraphs 71-74 with table
    rows11=[[x['pdb'],x['shell'],x['r4'],x['r6'],x['r8']] for x in P]
    els=[make_t(['PDB','First-shell nonprotein contact','Pocket ≤4 Å','Pocket ≤6 Å','Pocket ≤8 Å'],rows11,[1.6,4.0,3.2,3.2,3.2]),
         make_p('Components are listed once per entry across all catalytic rows; water, coenzymes and coenzyme analogues are omitted. All three radii used the same symmetry-aware neighbour search. Entries with at least one pocket component: 19 of 21 at 4 Å and 20 of 21 at 6 and 8 Å. The only change with radius is MPD in 8G41 chain B (5.86 Å from Zn). The earlier Cartesian asymmetric-unit search gave the same counts. Pocket proximity is not evidence of zinc coordination; the binary label of 8G41 rests on its first-shell contact.')]
    after(E[70],els)
    for i in (71,72,73,74): body.remove(E[i])
    settext(76,'The Zenodo analysis archive provides the original mmCIF snapshot and SHA-256 manifest, the sequence inventory, per-site measurements, the original and revision analysis scripts with software versions and run order, the full 38-row targeted screen, all 210 NAI pairings, the 21-entry inventory, the filter flow, the unresolved-source list and the alternate-location sensitivity outputs. The revision scripts (revision_2026_12) regenerate Tables II, S3b, S9c, S11 and S19–S33 and Figs. 1–4 from the same snapshot. Coordinate measurements remain conditional on the contact-definition algorithm. The selected-site density and metal validation files, diffraction data, PDB-REDO inputs, outputs and logs are in the same archive.')
    settext(79,'CheckMyMetal (https://cmm.minorlab.org; Gucwa et al., 2023, 2024) and wwPDB validation reports were accessed on 13 November 2026. The server output did not report a version number, and default parameters were used. CMM outputs are transcribed without increasing their reported precision. They are model-derived validation results, not separate experimental replicates.')
    settext(88,par(88).text+' 8G41 and 8G39 were measured at 1.5418 Å, where the Zn dispersive and absorptive terms are about f′ = −1.56 and f″ = 0.71 electrons (Henke et al., 1993). The deposited mmCIF records do not state whether f′ was applied in refinement. If it was not, the model would overestimate Zn scattering; −1.56 of 30 electrons is about 5% at low resolution, but the effect on difference density depends on the scattering model, resolution range and scaling, and we did not quantify it. 4XD2 was measured at 0.9537 Å, where f′ is about −0.14 electrons, so the dispersive term is unlikely to explain its major-position value. Anisotropic motion, radiation damage and partial occupancy are other untested contributors.')
    settext(93,'PDB-REDO re-refinement sensitivity',False)
    settext(94,par(94).text.replace('not refinements initiated by the present authors','not refinements initiated by the author'))
    settext(104,'Chain-specific zinc omit jobs',False)
    body.remove(E[103])
    # S19 note
    settext(121,par(121).text+' Without a resolution limit, the single negative entry is human ADH1A 1HSO (2.5 Å, R~free~ 0.191, water as fourth donor), with chain differences of +0.47° and −0.99° and an entry median of −0.26°. In that scenario the entry-weighted medians are 1.27° for 59 entries at ≤1.50 Å, 5.90° for 21 entries at 1.50–2.0 Å, 5.74° for 12 entries at 2.0–2.5 Å and 2.50° for six entries above 2.5 Å. Within the alcohol class the ≤1.50 Å median is 1.03° (37 entries), and within the amide class 5.78° (13 entries), so the resolution contrast mainly reflects ligand-class composition.')
    # New sections at end
    last=E[121]
    new=[]
    new.append(make_p('Donor accounting and four-coordinate indices',style='Heading 1',align=None,hl=False))
    rows20=[['Structural','Cys Sγ','968','2.34'],['Structural','Water O (7U9N C, HOH 503)','1','2.02'],['Catalytic','Cys Sγ','500','2.29'],['Catalytic','His Nε2','252','2.07'],['Catalytic','Fourth donor, ligand O/N/S','220','2.10'],['Catalytic','Fourth donor, water O','26','2.10']]
    new+= [make_cap('Table S20. Atom-level donor accounting at the primary cutoffs.'), make_t(['Site','Donor class','Contacts','Median Zn–donor (Å)'],rows20,[2.6,6.0,2.2,3.4]),
           make_p('The 242 structural observations contain 241 × 4 + 5 = 969 contacts: 968 Cys Sγ and one water oxygen. The catalytic Cys Sγ total is 2 × 252 − 4 = 500. The four observations without Cys46 Sγ are conformer B of 4NG5 chains A and B (PFB oxygen present) and conformer B of 6OWP chains A and B (ETF oxygen present). The 11 catalytic observations with no fourth donor are 1AXG B, 1HDX A and B, 1HDZ A and B, 1HSZ B, 3HUD A and B, 7ADH A and the two 0.20-occupancy 4XD2 positions. Fourth-donor contacts total 246 because the five five-contact rows contribute two each. The structural water in 7U9N chain C has occupancy 1.00 and B = 53.8 Å² (Zn 46.5 Å²) and is detected at all three cutoffs.')]
    new+= [make_cap('Table S21. Angular RMSD and four-coordinate indices for observations with four contacts at all cutoffs.'),
           make_t(['Site and fourth donor','Observations','Median angular RMSD (°)','Median τ~4~','τ~4~ range','Median τ~4~′'],[[r[0].replace('pyrazole n','pyrazole N')]+r[1:] for r in N['S21']],[4.6,2.4,2.6,1.8,2.2,2.0]),
           make_p('τ~4~ = [360° − (α + β)]/141° (Yang et al., 2007) and τ~4~′ (Okuniewski et al., 2015), with α and β the two largest donor–Zn–donor angles; both are 1 for an ideal tetrahedron. Classes use CCD component names: alcohol (PFB, ETF, B7F, DFB, BRB, VTG, EOH, 24B), amide (CXF, BNF, NMH, FPI, IBO, NWH, CCB, HPL, FXY), sulfoxide (SSB, DMS), pyrazole N (PYZ, PZO) and other (DKA, COD, CND).')]
    g=N['S22']
    rows22=[[a,b,c,f"{dd:.2f}",n] for a,b,c,dd,n in g['low']]
    new+= [make_cap('Table S22. Shortest Zn–Glu68 Oε distances at catalytic sites.'),
           make_t(['PDB','Chain','Conformer','Zn–Glu68 Oε (Å)','Detected contacts'],rows22,[2.0,1.6,2.2,3.2,2.8]),
           make_p(f"The table lists the eight shortest of {g['rows']} catalytic observations in {g['entries']} entries. Quartiles of the shortest distance are {g['q'][1]:.2f}, {g['q'][2]:.2f} and {g['q'][3]:.2f} Å (range {g['q'][0]:.2f}–{g['q'][4]:.2f} Å). No distance is below 3.5 Å and three are below 4.0 Å. Plapp et al. (2017) reported 3.7 and 4.8 Å for the minor and major Zn positions of 4XD2.")]
    new+= [make_p('NADH nicotinamide ring geometry',style='Heading 1',align=None,hl=False),
           make_cap('Table S23. Out-of-plane displacement of nicotinamide C4N and N1N in the 21 NAI entries.'),
           make_t(['PDB','NAI copies','C4N displacement (Å)','N1N displacement (Å)','Boat-like (same side)'],N['S23'],[2.0,2.0,3.4,3.4,3.2]),
           make_p('Displacements are measured from the least-squares plane through C2N, C3N, C5N and C6N. ‘Boat-like’ counts copies in which C4N and N1N lie on the same side of that plane. Puckering in deposited models depends strongly on the restraint dictionary used in refinement. For example, all four copies in 7U9N are nearly planar. These values are descriptive and were not used to assign redox state.')]
    r=X
    rows24=[[p,f"{r[p]['d']:.2f}",str(int(r[p]['Nobs'])),f"{r[p]['C']*100:.1f}",str(r[p]['Na']),f"{r[p]['Rfree']:.3f}",f"{r[p]['DPI']:.3f}",r[p]['ESU_Rfree'],f"{r[p]['Bavg']:.1f}",r[p]['wl']] for p in ['8G41','8G39','4XD2']]
    new+= [make_p('Coordinate precision of the H51Q models',style='Heading 1',align=None,hl=False),
           make_cap('Table S24. Diffraction-component precision index (DPI) and inputs.'),
           make_t(['PDB','d~min~ (Å)','Reflections','Completeness (%)','Atoms','R~free~','DPI (Å)','Deposited ESU (R~free~) (Å)','⟨B⟩ (Å²)','λ (Å)'],rows24,[1.3,1.3,1.9,1.9,1.3,1.3,1.4,2.2,1.4,1.3],size=8),
           make_p('DPI = (N~atoms~/n~obs~)^1/2^ C^−1/3^ d~min~ R~free~ (Cruickshank, 1999), the standard uncertainty of one coordinate of an atom with average B. N~atoms~ is the deposited total atom count; n~obs~ is _refine.ls_number_reflns_obs, which here equals the working-set reflections (105 749 for 8G41 against 105 750 work flags; the test sets of 2114 and 2396 reflections are excluded); C is the deposited completeness; ⟨B⟩ is the mean B of all modeled atoms in the deposited model. In the Monte Carlo propagation each Cartesian coordinate of every atom received independent Gaussian noise with σ = DPI × (B/⟨B⟩)^1/2^, so σ(r) = √3 σ. This gave standard uncertainties of 3.1–3.8° for single angles, 1.6–1.7° for catalytic and 1.0–1.2° for structural angular RMSD, and 0.08–0.09 Å for Zn–O distances (Table S3b). The model ignores correlations, restraints and anisotropy and applies an average-atom estimate to the heavier Zn, so the values are estimates under this error model, not upper bounds. Reading the DPI as a three-dimensional positional error (σ = DPI/√3 per coordinate) gives 1.8–2.2° for single angles and 2.6–3.0° for angle changes.')]
    S25=json.load(open('/home/claude/rev/S25.json')); PO=json.load(open('/home/claude/rev/polder.json')); PK=json.load(open('/home/claude/rev/packing.json'))
    new+= [make_p('Source-study assignment',style='Heading 1',align=None,hl=False),
           make_cap('Table S25. Entry, construct and source-study assignment for the 80 paired entries.'),
           make_t(['PDB','UniProt','Construct','Source (DOI or PMID)','Assignment rule','Fourth donor','Resolution (Å)','Difference (°)'],S25,[1.2,1.5,1.6,4.6,2.8,1.6,1.5,1.6],size=7.5),
           make_p('Assignment rule: the primary-citation DOI from the mmCIF citation category, otherwise its PMID. Two documented overrides were applied: 1YE3 and 4XD2 to Plapp et al. (2017), and the six H51Q entries to Plapp (2026). Entries whose records carry no DOI or PMID (all eight are “To be published” CXF complexes) remain unresolved. Construct is the first eight characters of the SHA-256 hash of the deposited sequence.')]
    CC12={'p41_OA':-0.0804,'p41_OB':0.0866,'p39_CA':0.5024,'p39_CB':0.5077,'p41_ZnA':0.0657,'p41_ZnB':0.2666,'p39_ZnA':-0.0071,'p39_ZnB':0.2225}
    rows26=[]
    lab={'p41_OA':('8G41','A','HOH 548 O'),'p41_OB':('8G41','B','HOH 590 O'),'p39_CA':('8G39','A','CXF (whole ligand); O9 sampled'),'p39_CB':('8G39','B','CXF (whole ligand); O9 sampled'),'p41_ZnA':('8G41','A','Zn 401'),'p41_ZnB':('8G41','B','Zn 401'),'p39_ZnA':('8G39','A','Zn 401'),'p39_ZnB':('8G39','B','Zn 401')}
    for k in ['p41_OA','p41_OB','p39_CA','p39_CB','p41_ZnA','p41_ZnB','p39_ZnA','p39_ZnB']:
        v=PO[k]; a=lab[k]; rows26.append([a[0],a[1],a[2],f"{CC12[k]:.2f}",f"{v['cc13']:.2f}",f"{v['cc23']:.2f}",f"{v['polder_at']:.1f}",f"{v['omit_at']:.1f}"])
    new+= [make_p('Polder omit maps',style='Heading 1',align=None,hl=False),
           make_cap('Table S26. Polder omit-map validation for the H51Q fourth donors and catalytic zinc.'),
           make_t(['PDB','Chain','Omitted selection','CC(1,2)','CC(1,3)','CC(2,3)','Polder map at atom (σ)','Omit map at atom (σ)'],rows26,[1.1,1.0,4.2,1.4,1.4,1.4,2.4,2.4],size=8),
           make_p('Polder maps were calculated with mmtbx.polder in cctbx 2025.11 from the deposited model, the deposited intensities and the original test-set flags (Liebschner et al., 2017). Map 1 is calculated from the model with the omitted atoms, map 2 from the model without them, and map 3 is the Polder map from the observed data. CC(1,3) exceeds both CC(1,2) and CC(2,3) in every case, the criterion recommended by Liebschner et al. (2017). The omitted selections were HOH 548 O (8G41 A), HOH 590 O (8G41 B), all CXF 404 atoms (8G39 A and B) and Zn 401 in each chain. The relatively high CC(2,3) for CXF reflects partial overlap of the ligand with neighbouring modeled atoms. Positive density supports the presence of the modeled atoms but does not measure water protonation, the positional uncertainty of the CXF oxygen or angle changes of a few degrees. CC values also depend on the solvent mask and on the model used. The program reported for every selection that the Polder map is likely to show the omitted atoms. Map values are interpolated at the deposited atom position and scaled by the whole-map standard deviation. Single-atom selections give little solvent-mask difference, so for Zn the Polder and conventional omit values are nearly identical. Map coefficients and logs are in the Zenodo archive.')]
    rows27=[[ch,str(PK[ch]['n41']),str(PK[ch]['n39']),str(PK[ch]['shared']),f"{PK[ch]['jacc']:.2f}",'0','0'] for ch in 'AB']
    new+= [make_p('Lattice environment of the H51Q pair',style='Heading 1',align=None,hl=False),
           make_cap('Table S27. Protein residues in lattice contact in 8G41 and 8G39.'),
           make_t(['Chain','Contact residues, 8G41','Contact residues, 8G39','Shared','Jaccard index','Within 15 Å of catalytic Zn, 8G41','Within 15 Å of catalytic Zn, 8G39'],rows27,[1.4,2.4,2.4,1.4,1.8,3.0,3.0],size=8),
           make_p('A residue is in lattice contact when any non-hydrogen atom lies within 4 Å of a non-water atom in a lattice-translated copy. Contacts within the asymmetric unit (the A–B dimer interface) are excluded. Both models are P1 with nearly identical cells, so lattice-translated copies are the only crystal contacts.')]
    W=json.load(open('/home/claude/rev/within.json')); RG=json.load(open('/home/claude/rev/redo_geom.json')); CCN=json.load(open('/home/claude/rev/ccnames.json'))
    CLS={'HOH':'Water'}
    for c in 'PFB ETF B7F DFB BRB VTG EOH 24B'.split(): CLS[c]='Alcohol'
    for c in 'CXF BNF NMH FPI IBO NWH CCB HPL FXY'.split(): CLS[c]='Amide'
    for c in 'SSB DMS'.split(): CLS[c]='Sulfoxide'
    for c in 'PYZ PZO'.split(): CLS[c]='Pyrazole N'
    for c in 'DKA COD CND'.split(): CLS[c]='Other'
    donor={'Water':'water O','Alcohol':'hydroxyl O','Amide':'carbonyl O','Sulfoxide':'S=O oxygen','Pyrazole N':'ring N','Other':''}
    oth={'DKA':'carboxylate O','COD':'S','CND':'N'}
    rows28=[[c,CCN.get(c,'').capitalize() if c!='HOH' else 'Water',CLS[c] if CLS[c]!='Other' else 'Other',oth.get(c,donor[CLS[c]])] for c in sorted(CLS,key=lambda c:(['Water','Alcohol','Amide','Sulfoxide','Pyrazole N','Other'].index(CLS[c]),c))]
    new+= [make_p('Fourth-donor classes and grouping sensitivity',style='Heading 1',align=None,hl=False),
           make_cap('Table S28. Chemical Component Dictionary codes of the fourth catalytic donor and their class.'),
           make_t(['CCD code','Component name','Class','Coordinating atom'],rows28,[1.6,7.0,2.4,3.0],size=8),
           make_p('Each code was assigned to one class by the functional group carrying the coordinating atom. No catalytic observation had fourth donors from two classes; the two-candidate rows (1HLD, 5VJ5, 5VJG) contain two atoms of the same class. ‘Other’ is restricted to the three codes listed.')]
    rows29=[['All entries, entry-weighted',k,str(W[k]['n']),f"{W[k]['entry']:.2f}"] for k in ['Alcohol','Amide','Water','Other']]
    rows29+=[['Source-weighted (median of source medians)',k,str(W[k]['src_groups'])+' sources',f"{W[k]['src_weighted']:.2f}"] for k in ['Alcohol','Amide','Water','Other']]
    rows29+=[['Excluding 16-entry temperature series','Alcohol',str(W['Alcohol']['excl_big_n']),f"{W['Alcohol']['excl_big']:.2f}"]]
    rows29+=[['Within construct '+r[0]+(' (wild type)' if r[0]=='5d04a6a4' else ' (H51Q)' if r[0]=='bc593a7d' else ''),r[1],f"{r[2]} ({r[5]} source{'s' if r[5]>1 else ''})",f"{r[3]:.2f}"] for r in W['within'] if r[0] in ('5d04a6a4','bc593a7d')]
    rows29+=[['Resolution '+r[0]+' Å',r[1],f"{r[2]} ({r[3]} sources)",f"{r[4]:.2f}"] for r in W['bands']]
    new+= [make_cap('Table S29. Catalytic-minus-structural angular RMSD difference by fourth-donor class under alternative groupings.'),
           make_t(['Grouping','Class','Entries','Median difference (°)'],rows29,[6.6,2.2,3.2,2.6],size=8),
           make_p('Values are medians of entry-level differences unless stated. The temperature series is 10.1107/S2059798322008361 (16 alcohol entries). Within-construct rows use the 80-entry paired set; entries of one construct share sequence but can differ in source, crystal form and resolution (Table S25). Two other constructs contain two classes each with one or two entries (c3a9e593: 1U3W amide 7.47°, 1HT0 water 5.90°; 544dcdd4: 5CDT alcohol 0.34°, 5CDU other 2.74°). No grouping removes the overlap of class with protein variant and laboratory; the rows show that the class ordering does not depend on one series or construct.')]
    ang_order=['Cys174 / Cys46','Cys174 / His67','Cys174 / Oxygen','Cys46 / His67','Cys46 / Oxygen','His67 / Oxygen','RMSD']
    rows30=[[a if a!='RMSD' else 'Catalytic angular RMSD',f"{RG['delta']['deposited_A'][a]:+.2f}",f"{RG['delta']['deposited_B'][a]:+.2f}",f"{RG['delta']['final_A'][a]:+.2f}",f"{RG['delta']['final_B'][a]:+.2f}"] for a in ang_order]
    new+= [make_p('H51Q geometry after re-refinement',style='Heading 1',align=None,hl=False),
           make_cap('Table S30. Changes from 8G41 to 8G39 in the deposited models and in the final PDB-REDO models of the deposited inputs.'),
           make_t(['Quantity','Deposited, A','Deposited, B','PDB-REDO final, A','PDB-REDO final, B'],rows30,[4.8,2.4,2.4,2.8,2.8],size=8),
           make_p(f"All values are degrees (8G39 minus 8G41, same chain label). PDB-REDO jobs used the deposited models and the original test sets (Table S17). In the final models the catalytic angular RMSD was {RG['final']['8G41']['A']['rms']:.2f}° and {RG['final']['8G41']['B']['rms']:.2f}° for 8G41 and {RG['final']['8G39']['A']['rms']:.2f}° and {RG['final']['8G39']['B']['rms']:.2f}° for 8G39, and Zn–O was {RG['final']['8G41']['A']['zno']:.2f}/{RG['final']['8G41']['B']['zno']:.2f} Å and {RG['final']['8G39']['A']['zno']:.2f}/{RG['final']['8G39']['B']['zno']:.2f} Å. R-free rose from 0.177 to 0.207 (8G41) and from the PDB-REDO recalculated 0.160 to 0.226 (8G39; deposited record 0.191), and the 8G39 Zn atoms became isotropic. Only the Cys174/Cys46 change keeps its sign in all four columns and under the chain swap of Table S3b.")]
    TS=json.load(open('/home/claude/rev/tests.json')); SCJ=json.load(open('/home/claude/rev/structconn.json'))
    fp=lambda p: f"{p:.1e}".replace('e-0','e-').replace('e-',' × 10^−')+'^'
    mc,ms=TS['mixed_con'],TS['mixed_src']
    R3=json.load(open('/home/claude/rev/round3.json'))
    cb=R3['cluster_boot']; ep=R3['exact_perm']
    rows31=[['Cluster bootstrap over constructs (20 000 draws)','Amide minus alcohol, construct-level medians','33 constructs',f"{cb['construct_diff']:.2f} (95% interval {cb['construct_ci'][0]:.2f}–{cb['construct_ci'][1]:.2f})",'Primary'],
            ['Cluster bootstrap over constructs (20 000 draws)','Amide minus alcohol, entry-level medians','80 entries',f"{cb['entry_diff']:.2f} (95% interval {cb['entry_ci'][0]:.2f}–{cb['entry_ci'][1]:.2f})",'Primary']]
    for code,lab in (('one','unresolved entries as one source'),('sep','each unresolved entry its own source'),('excl','unresolved entries excluded')):
        c=R3['crossed_'+code]; a=c['amide']
        rows31.append([f"Mixed model, crossed construct and source intercepts ({lab})",'Amide minus alcohol, adjusted for resolution',f"{c['n']} entries, {c['n_con']} constructs, {c['n_src']} sources",f"{a[0]:.2f} (95% CI {a[2]:.2f}–{a[3]:.2f}); resolution {c['res'][0]:+.2f} ± {c['res'][1]:.2f} per Å",'Sensitivity'])
    for k,v in ep['per_construct'].items():
        rows31.append([f"Within construct {k}",'Amide minus alcohol median',f"{v['n_alc']} alcohol, {v['n_amide']} amide entries",f"{v['diff']:.2f}",'Descriptive'])
    rows31.append(['Exact permutation within the two constructs above','Sum of the two median differences',f"{ep['n_perm']} arrangements",f"{ep['obs']:.2f}; P = {ep['p']:.1e}".replace('e-0','e-').replace('e-',' × 10^−')+'^','Conditional on two constructs'])
    rows31+=[['Mann–Whitney on construct-level medians','Alcohol vs amide','17 vs 14 constructs (2 shared)','0.98 vs 6.19; P = '+fp(TS['con_MW']['p']),'Descriptive'],
             ['Mann–Whitney on source-level medians','Alcohol vs amide','13 vs 8 sources (unresolved as one)',f"{TS['src_MW']['medians'][0]:.2f} vs {TS['src_MW']['medians'][1]:.2f}; P = "+fp(TS['src_MW']['p']),'Descriptive'],
             ['Kruskal–Wallis on construct-level medians','Four classes','17, 14, 5, 5 constructs','P = '+fp(TS['con_KW']['p']),'Descriptive']]
    new+= [make_p('Clustered tests of the donor-class association',style='Heading 1',align=None,hl=False),
           make_cap('Table S31. Estimates of the alcohol–amide difference in the paired angular RMSD offset under clustering.'),
           make_t(['Analysis','Contrast','Units','Estimate (°)','Role'],rows31,[4.6,3.6,3.4,4.4,1.8],size=8),
           make_p('Units: an entry is one PDB entry (median over its qualifying chains), a construct is one deposited sequence, and a source is one primary citation. Two constructs (5d04a6a4, bc593a7d) and four source studies contribute to more than one class, so class groups are not independent. The cluster bootstrap resamples constructs with replacement and keeps all entries of each drawn construct. The mixed models (statsmodels 0.15, restricted maximum likelihood) have donor class and resolution as fixed effects and crossed random intercepts for construct and source study; Wald intervals from 33 constructs and 26–34 sources are approximate. The exact permutation shuffles class labels only within the two constructs that contain both alcohol and amide complexes, keeping the number of entries of each class fixed in each construct; the statistic is the sum of the two amide-minus-alcohol median differences. It tests the class contrast only within these two constructs, where class still overlaps with source study and crystallization. Rank tests compare distributions, not medians, and treat overlapping groups as independent; they are given as descriptive comparisons.')]
    rows32=[['Catalytic','252',str(SCJ['by_site'].get('catalytic|identical',0)),'1','1AXG chain B: trifluoroethanol O at 2.72 Å, beyond the 2.6 Å O cutoff'],
            ['Structural','242',str(SCJ['by_site'].get('structural|identical',0)),'0','–'],
            ['All','494',str(SCJ['counts']['identical']),'1','']]
    new+= [make_p('Agreement with deposited metal-link records',style='Heading 1',align=None,hl=False),
           make_cap('Table S32. Agreement of zinc donor sets with the deposited struct_conn metal-link (metalc) records.'),
           make_t(['Site','Observations','Identical donor sets','Different','Explanation'],rows32,[2.2,2.2,3.0,2.0,8.0],size=8),
           make_p('All 114 entries with an assigned zinc site contain metalc records. A record was kept for a site-conformer observation when the alternate-conformer label of the zinc or of its partner was blank or matched the conformer analysed. Donor atoms were compared by residue name, residue number and atom name. The deposited records are partly generated from distances during annotation, so agreement shows consistency with the archive annotation rather than independent chemical validation.')]
    D=R3['dist']
    rows33=[[{'O':'Oxygen','N':'Nitrogen','S':'Sulfur'}[k],str(D[k]['n']),f"{D[k]['median']:.2f}",f"{D[k]['p5']:.2f}–{D[k]['p95']:.2f}",f"{D[k]['max']:.2f}",('2.6' if k in 'NO' else '3.0'),f"{D[k]['n_above']} (> {'2.4' if k in 'NO' else '2.5'} Å)"] for k in ('O','N','S')]
    new+= [make_p('Distribution of candidate Zn–donor distances',style='Heading 1',align=None,hl=False),
           make_cap('Table S33. Zn–donor distances of all assigned candidate donors at the primary cutoffs.'),
           make_t(['Donor atom','Contacts','Median (Å)','5th–95th percentile (Å)','Maximum (Å)','Cutoff (Å)','Long contacts'],rows33,[2.4,1.8,2.0,3.4,2.2,1.8,3.2],size=8),
           make_p('Contacts are pooled over the 494 site-conformer observations and include protein and ligand donors. Most contacts lie well inside the search radii; the few long contacts are listed in the per-site table of the Zenodo archive. Large PDB surveys describe how metal–donor distances spread with resolution and coordination environment (Laitaoja *et al.*, 2013; Bazayeva *et al.*, 2024).')]
    CR=json.load(open('/home/claude/rev/common_refine.json'))
    DEP={'A':{'Cys174 / Cys46':2.08,'Cys174 / His67':-0.24,'Cys174 / Oxygen':-3.24,'Cys46 / His67':-0.13,'Cys46 / Oxygen':3.75,'His67 / Oxygen':-4.23,'RMSD':1.72},'B':{'Cys174 / Cys46':3.56,'Cys174 / His67':-4.30,'Cys174 / Oxygen':-3.42,'Cys46 / His67':3.51,'Cys46 / Oxygen':-0.64,'His67 / Oxygen':-0.83,'RMSD':1.33}}
    order=['Cys174 / Cys46','Cys174 / His67','Cys174 / Oxygen','Cys46 / His67','Cys46 / Oxygen','His67 / Oxygen','RMSD']
    rows34=[[k if k!='RMSD' else 'Catalytic angular RMSD']+[f"{v:+.2f}" for v in (DEP['A'][k],DEP['B'][k],CR['iso']['delta']['A'][k],CR['iso']['delta']['B'][k],CR['aniso']['delta']['A'][k],CR['aniso']['delta']['B'][k])] for k in order]
    st=lambda p,m: CR[m][p]['stats']
    rows34+=[['R-work / R-free, 8G41','0.155 / 0.177','',f"{st('8G41','iso')['rf'][0]:.3f} / {st('8G41','iso')['rf'][1]:.3f}",'',f"{st('8G41','aniso')['rf'][0]:.3f} / {st('8G41','aniso')['rf'][1]:.3f}",''],
             ['R-work / R-free, 8G39','0.146 / 0.191','',f"{st('8G39','iso')['rf'][0]:.3f} / {st('8G39','iso')['rf'][1]:.3f}",'',f"{st('8G39','aniso')['rf'][0]:.3f} / {st('8G39','aniso')['rf'][1]:.3f}",'']]
    new+= [make_p('Common-protocol re-refinement of the H51Q pair',style='Heading 1',align=None,hl=False),
           make_cap('Table S34. Changes from 8G41 to 8G39 in the deposited models and after re-refinement of both models with one protocol.'),
           make_t(['Quantity','Deposited, A','Deposited, B','Isotropic, A','Isotropic, B','Anisotropic, A','Anisotropic, B'],rows34,[3.8,2.0,2.0,2.2,2.2,2.3,2.3],size=8),
           make_p(f"Angle values are degrees (8G39 minus 8G41, same chain label). Both deposited models were refined against their deposited intensities and original test sets with Servalcat 0.4.142 (refine_xtal_norefmac), the CCP4 monomer library, riding hydrogen atoms, ten cycles and automatic weighting; only Zn–donor distances were restrained at the zinc sites. Deposited R values are from the PDB records. The R values recalculated from the deposited coordinates before refinement were {st('8G41','iso')['r0'][0]:.3f} / {st('8G41','iso')['r0'][1]:.3f} for 8G41 and {st('8G39','aniso')['r0'][0]:.3f} / {st('8G39','aniso')['r0'][1]:.3f} for 8G39 (anisotropic input). For 8G39 the recalculated R-free (0.156) was lower than the deposited value (0.191) and rose to 0.172 in the first cycle while R-work did not change; PDB-REDO likewise recalculated 0.160 before refinement (Table S17). The deposited 8G41 model has isotropic and the deposited 8G39 model anisotropic displacement parameters, so the deposited pair itself was not refined with one protocol.")]
    new+= [make_p('References',style='Heading 1',align=None,hl=False)]
    SIREF=['Bazayeva M, Andreini C, Rosato A. A database overview of metal-coordination distances in metalloproteins. *Acta Crystallogr D Struct Biol* 2024;**80**:362–76.', 'Laitaoja M, Valjakka J, Jänis J. Zinc coordination spheres in protein structures. *Inorg Chem* 2013;**52**:10983–91.', 'Cruickshank DWJ. Remarks about protein structure precision. *Acta Crystallogr D Biol Crystallogr* 1999;**55**:583–601.', 'Gucwa M, Bijak V, Zheng H *et al.* CheckMyMetal (CMM): validating metal-binding sites in X-ray and cryo-EM data. *IUCrJ* 2024;**11**:871–7.', 'Gucwa M, Lenkiewicz J, Zheng H *et al.* CMM—An enhanced platform for interactive validation of metal binding sites. *Protein Sci* 2023;**32**:e4525.', 'Henke BL, Gullikson EM, Davis JC. X-ray interactions: photoabsorption, scattering, transmission, and reflection at E = 50–30,000 eV, Z = 1–92. *At Data Nucl Data Tables* 1993;**54**:181–342.', 'Joosten RP, Long F, Murshudov GN *et al.* The PDB_REDO server for macromolecular structure model optimization. *IUCrJ* 2014;**1**:213–20.', 'Křivý I, Gruber B. A unified algorithm for determining the reduced (Niggli) cell. *Acta Crystallogr A* 1976;**32**:297–8.', 'Liebschner D, Afonine PV, Moriarty NW *et al.* Polder maps: improving OMIT maps by excluding bulk solvent. *Acta Crystallogr D Struct Biol* 2017;**73**:148–57.', 'Okuniewski A, Rosiak D, Chojnacki J *et al.* Coordination polymers and molecular structures among complexes of mercury(II) halides with selected 1-benzoylthioureas. *Polyhedron* 2015;**90**:47–57.', 'Plapp BV. Histidine-51 facilitates the conformational change and deprotonation of horse liver alcohol dehydrogenase–NAD⁺ complexes. *Biochemistry* 2026;**65**:3486–500.', 'Plapp BV, Savarimuthu BR, Ferraro DJ *et al.* Horse liver alcohol dehydrogenase: zinc coordination and catalysis. *Biochemistry* 2017;**56**:3632–46.', 'Yang L, Powell DR, Houser RP. Structural variation in copper(I) complexes with pyridylmethylamide ligands: structural analysis with a new four-coordinate geometry index, τ~4~. *Dalton Trans* 2007:955–64.']
    for s in sorted(SIREF,key=str.lower): new.append(make_p(s,align='l',hl=False))
    after(last,new)
    # fix "[17]" style or "et al." italic not needed; replace any remaining 'Online Resource' text
    for p in d.paragraphs:
        if 'Online Resource' in p.text:
            t=p.text.replace('Online Resources 4–6','the Zenodo archive').replace('Online Resource 1','this document').replace('Online Resource 2','the Zenodo archive').replace('Online Resource 3','the Zenodo archive').replace('Online Resource 4','the Zenodo archive').replace('Online Resource 5','the Zenodo archive').replace('Online Resource 6','the Zenodo archive')
            for r in list(p.runs): r._r.getparent().remove(r._r)
            add_runs(p,t,hl=mark)
        if '[17]' in p.text or 'the present authors' in p.text:
            t=p.text.replace(' [17]',' (Joosten et al., 2014)').replace('the present authors','the author')
            for r in list(p.runs): r._r.getparent().remove(r._r)
            add_runs(p,t,hl=mark)
    for p in d.paragraphs:
        t=p.text
        t2=t.replace('. the Zenodo archive','. The Zenodo archive').replace('(the Zenodo archive)','(in the Zenodo archive)').replace('See the Zenodo archive for','See the Zenodo archive for')
        if t2!=t:
            for r in list(p.runs): r._r.getparent().remove(r._r)
            add_runs(p,t2,hl=mark)
    # replace Figure S2 image
    for rel in d.part.rels.values():
        if 'image' in rel.reltype and rel.target_part.partname.endswith('image2.png'):
            rel.target_part._blob=open('/home/claude/rev/FigS2_map_planes.png','rb').read()
    d.save(path)
build('/home/claude/out/ps/Supplementary_Information.docx',False)
print('ok')
