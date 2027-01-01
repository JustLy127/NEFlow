"""Concise, template-derived Word SI from accepted scientific result records.

Only word/document.xml is replaced. Styles, page defaults, relationships and
other opaque template parts are copied byte-for-byte; no desktop Office or
document-library installation is required on the compute platform.
"""
from __future__ import annotations
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path
import re
from zipfile import ZipFile
import xml.etree.ElementTree as E

from . import bibliography, common
from . import __version__

TEMPLATE = Path(__file__).parent / 'resources' / 'si_reference.docx'
TEMPLATE_HASH = 'fbbb266aed652d9ef3c9ba8008aeb71846d0662cb1385b9300de6d39c6642410'
W = 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'
XML = 'http://www.w3.org/XML/1998/namespace'
NS = {'w': W}
E.register_namespace('w', W)


def _q(name): return '{' + W + '}' + name
def _hash(data): return hashlib.sha256(data).hexdigest()
def _finite(value):
    x = float(value)
    if not math.isfinite(x): raise ValueError('Nonfinite SI source data')
    return x


def _clean(source):
    """Retain formatting while removing source prose, IDs and hidden samples."""
    value = deepcopy(source)
    for key in list(value.attrib):
        if 'paraId' in key or 'textId' in key or 'rsid' in key: value.attrib.pop(key)
    if value.tag == _q('p'):
        for child in list(value):
            if child.tag != _q('pPr'): value.remove(child)
        ppr = value.find('w:pPr', NS)
        if ppr is not None:
            for sect in ppr.findall('w:sectPr', NS): ppr.remove(sect)
    return value


def _run(p, text, *, superscript=False, size=None, bold=False):
    run = E.SubElement(p, _q('r')); props = E.SubElement(run, _q('rPr'))
    E.SubElement(props, _q('rFonts'), {_q('ascii'):'Arial', _q('hAnsi'):'Arial', _q('cs'):'Arial'})
    E.SubElement(props, _q('color'), {_q('val'):'000000'})
    if superscript: E.SubElement(props, _q('vertAlign'), {_q('val'):'superscript'})
    if bold: E.SubElement(props, _q('b'))
    if size:
        E.SubElement(props, _q('sz'), {_q('val'):str(round(size*2))})
        E.SubElement(props, _q('szCs'), {_q('val'):str(round(size*2))})
    E.SubElement(run, _q('t'), {'{'+XML+'}space':'preserve'}).text = str(text)
    return run


def _paragraph(prototype, parts, registry=None, *, size=None, bold=False):
    p = _clean(prototype)
    for item in parts:
        text, refs = item if isinstance(item, tuple) else (item, [])
        _run(p, text, size=size, bold=bold)
        if refs: _run(p, registry.cite(refs), superscript=True, size=size)
    return p


def _route(route):
    match = re.search(r'(?i)([A-Za-z][A-Za-z0-9-]*)/([^\s]+)', str(route))
    if not match: raise ValueError('SI cannot describe a malformed Gaussian route')
    functional, basis = match.groups()
    display = {'wb97xd':'ωB97X-D','m062x':'M06-2X','pbe1pbe':'PBE0'}.get(functional.lower(), functional)
    if re.search(r'(?i)EmpiricalDispersion\s*=\s*GD3BJ', route): display += '-D3(BJ)'
    model = 'SMD' if re.search(r'(?i)\bSMD\b', route) else 'IEFPCM' if 'scrf' in route.lower() else None
    solvent = re.search(r'(?i)Solvent\s*=\s*([A-Za-z0-9_-]+)', route)
    return display+'/'+basis, model, solvent.group(1) if solvent else None


def _level(route):
    method, model, solvent = _route(route)
    return method + ' level' + (f' with {model} solvation for {solvent.lower()}' if model and solvent else '')


def _log_sources(project, opt, sp, thermal, property_rows):
    sources = {}
    for group in (opt.values(), sp.values(), thermal.values(), property_rows or []):
        for row in group:
            for key in ('opt_log','log','sp_log','stdout'):
                if not row.get(key): continue
                p = common.project_path(project, row[key])
                if not p.is_file(): raise ValueError('SI source file is absent: '+str(p))
                sources[str(p)] = common.sha256(p)
    return sources


def _versions(sources):
    found = {}
    for path in sources:
        # Headers are read, never executed; revision/year are not copied from
        # the reference document when absent from accepted outputs.
        with Path(path).open(encoding='utf-8', errors='replace') as f:
            text = ''.join(next(f, '') for _ in range(150))
        patterns = {
            'Gaussian': r'(?:Gaussian\s+16[^\n]{0,40}?(?:Rev(?:ision)?[.\s]*|Rev))([A-Za-z]\.\d+)',
            'Shermo': (r'(?im)^[ \t]*Shermo(?:'
                       r':[ \t]+A general code for calculating molecular thermochemistry properties[ \t]*\r?\n[ \t]*Version[ \t]+'
                       r'|[ \t]*(?:version:?[ \t]*|v)?)([0-9]+\.[0-9]+(?:\.[0-9]+)?)\b'),
            'xTB': r'(?i)\bxtb\s+(?:version\s*)?([0-9]+\.[0-9]+(?:\.[0-9]+)?)',
            'Molclus': r'(?i)\bMolclus\s+(?:version\s*|v)?([0-9]+\.[0-9]+(?:\.[0-9]+)?)',
            'Multiwfn': r'(?i)\bMultiwfn\s+(?:version\s*|v)?([0-9]+\.[0-9]+(?:\.[0-9]+)?)'}
        for name, pattern in patterns.items():
            match = re.search(pattern, text)
            if match:
                found.setdefault(name, set()).add(match.group(1))
    return {k: sorted(v) for k,v in found.items()}


def _version_label(versions, name, fallback):
    values = versions.get(name, [])
    return fallback + (' (revision '+', '.join(values)+')' if values and name=='Gaussian'
                       else ' (version '+', '.join(values)+')' if values else '')


def method_paragraphs(cfg, result, opt, versions):
    """Text/citation parts; deliberately omit the user's excluded SI details."""
    mode = cfg.get('search', {}).get('mode', 'md')
    starts = cfg.get('search', {}).get('md_starts', 1)
    sample = cfg.get('sampling', {}); selection = cfg.get('selection', {})
    workflow_label = 'NMR' if cfg.get('workflow') == 'nmr' else 'ECD'
    first = [
        (f"The conformer-weighted {workflow_label} computational workflow was automated using NEFlow (version {__version__})", ['neflow']),
        '. ',
    ]
    if mode in ('gentor','hybrid'):
        first.append(('Candidate conformations were generated by systematic torsion scanning with gentor, distributed with Molclus', ['molclus']))
        first.append('. ')
    if mode in ('md','hybrid'):
        settings = (f" ({starts} trajector{'y' if starts==1 else 'ies'}, {sample['temperature_K']:g} K, "
                    f"{sample['time_ps']:g} ps each)" if 'temperature_K' in sample and 'time_ps' in sample else '')
        first.append((f"Conformational sampling was performed using {_version_label(versions,'xTB','xTB')} at the GFN0-xTB level"+settings, ['xtb','gfn0']))
        first.append('. ')
    refinements = 'GFN0-xTB and GFN2-xTB' if mode in ('md','hybrid') else 'GFN2-xTB'
    screen=result.get('sampling_screen') or {}
    if screen.get('rejected_count'):
        first.append(f"Of {screen['count']} sampled MD geometries, {screen['rejected_count']} failed structural identity checks and were excluded; the remaining {screen['accepted_count']} geometries were retained for refinement. ")
    refs = ['molclus','gfn2','gbsa'] + (['gfn0'] if mode in ('md','hybrid') else [])
    solvent = cfg.get('solvent', {}).get('gaussian')
    first.append((f"The candidate geometries were refined with {refinements} using {_version_label(versions,'Molclus','Molclus')}, with GBSA solvation"
                  +(f' for {solvent.lower()}' if solvent else '')+' at the GFN2-xTB step', refs))
    if all(k in selection for k in ('isostat_energy_kcal','isostat_geometry_A','window_kcal')):
        first.append(f". Duplicate removal used energy and geometry thresholds of {selection['isostat_energy_kcal']:g} kcal/mol and {selection['isostat_geometry_A']:g} Å, respectively; conformers within {selection['window_kcal']:g} kcal/mol were selected for DFT refinement")
    first.append('. ')
    methods = cfg.get('methods', {})
    if methods.get('opt_route'):
        first.append((f"Geometry optimizations and vibrational frequency calculations were performed using {_version_label(versions,'Gaussian','Gaussian 16')} at the "+_level(methods['opt_route']), ['gaussian']+bibliography.route_references(methods['opt_route'])))
        first.append('. ')
        if all(row.get('frequencies_cm1') and all(_finite(f)>0 for f in row['frequencies_cm1']) for row in opt.values()):
            first.append('No imaginary frequencies were found for the retained conformers. ')
    if methods.get('sp_route'):
        first.append(('Single-point energies were evaluated at the '+_level(methods['sp_route']), bibliography.route_references(methods['sp_route'])))
        first.append('. ')
    first.append((f"Conformer populations were derived from the Gibbs free energies obtained using {_version_label(versions,'Shermo','Shermo')}", ['shermo']))
    first.append('. ')
    second = []
    if cfg['workflow']=='nmr':
        if result.get('nmr_append'):
            second.append('Additional NMR shielding calculations were performed using the previously optimized conformers and the same Boltzmann populations. ')
        route = methods.get('property_route')
        if route:
            second += [('NMR isotropic shielding constants were calculated by the GIAO approach at the '+_level(route), bibliography.route_references(route)), '. ']
        second += ['The calculated shielding constants were averaged according to the Boltzmann populations of the retained conformers. ',
                   ('The averaged shielding values were prepared for subsequent comparison with experimental NMR data using the DP4+ Excel spreadsheet', ['dp4']), '.']
        if result.get('dp4_analysis'):
            second = second[:-2] + [('DP4+ probabilities were evaluated using the original Excel spreadsheet and the assigned experimental NMR data', ['dp4']), '.']
    else:
        if result.get('ecd_append'):
            second.append('Additional TDDFT calculations were performed using the previously optimized conformers and the same Boltzmann populations. ')
        branches = result.get('functional_results') or [{'route': methods.get('property_route'), 'label': ''}]
        parts = []
        for branch in branches:
            route = branch.get('route')
            if route:
                parts.append(_level(route))
        if parts:
            refs = list(dict.fromkeys(k for branch in branches for k in bibliography.route_references(branch.get('route',''))))
            second += [('TDDFT ECD calculations were performed on the retained conformers using the '+ '; '.join(parts), refs), '. ']
        second += [(f"The overall ECD spectrum{' for each method was' if len(branches)>1 else ' was'} obtained by Boltzmann weighting and processed using {_version_label(versions,'Multiwfn','Multiwfn')}", ['multiwfn','multiwfn2024']), '.']
    return first, second


def _keep_next(paragraph, enabled=True):
    props = paragraph.find('w:pPr', NS)
    if props is None:
        props = E.Element(_q('pPr')); paragraph.insert(0, props)
    for item in props.findall('w:keepNext', NS): props.remove(item)
    if enabled: E.SubElement(props, _q('keepNext'))


def _table(prototype, rows, *, coordinate=False, keep_together=False):
    table = deepcopy(prototype)
    source_rows = table.findall('w:tr', NS)
    header = source_rows[0]; body = next(r for r in source_rows[1:] if len(r.findall('w:tc',NS))==4)
    for row in source_rows: table.remove(row)
    for ordinal, values in enumerate(rows):
        proto = header if len(values)==1 or (not coordinate and ordinal==0) else body
        row = deepcopy(proto)
        for child in list(row):
            if child.tag==_q('tc'): row.remove(child)
        rowprops = row.find('w:trPr',NS)
        if rowprops is not None:
            for height in rowprops.findall('w:trHeight',NS): rowprops.remove(height)
        proto_cells = proto.findall('w:tc',NS)
        for j,value in enumerate(values):
            cell = deepcopy(proto_cells[min(j,len(proto_cells)-1)])
            p = cell.find('w:p',NS)
            for child in list(cell):
                if child.tag!=_q('tcPr'): cell.remove(child)
            pp = _paragraph(p, [str(value)], size=8 if coordinate else None)
            # Keep only a short population table together. Its final row must
            # release the chain so the following prose/appendix can paginate.
            keep = (ordinal < len(rows)-1 if keep_together else ordinal==0)
            if coordinate:
                keep = len(values)==1 or values==['Element','x','y','z']
            _keep_next(pp, keep)
            cell.append(pp); row.append(cell)
        if not coordinate and ordinal==0:
            if rowprops is None: rowprops = E.Element(_q('trPr')); row.insert(0,rowprops)
            E.SubElement(rowprops,_q('tblHeader'))
        if coordinate:
            if rowprops is None: rowprops = E.Element(_q('trPr')); row.insert(0,rowprops)
            E.SubElement(rowprops,_q('cantSplit'))
        table.append(row)
    return table


def _immutable(path, data):
    from .publication import immutable_bytes
    immutable_bytes(path,data,label='SI')


def generate(project, cfg, structure, result, opt, sp, thermal, *, coordinates, weighted_rows=None, property_rows=None, output_dir=None):
    project = Path(project); folder = common.project_path(project, output_dir or project/'results'); folder.mkdir(parents=True,exist_ok=True)
    if result.get('complete') is not True: raise ValueError('SI requires accepted complete result data')
    ids = [row['id'] for row in result['populations']]
    if len(ids)!=len(set(ids)) or any(set(group)!=set(ids) for group in (opt,sp,thermal,coordinates)):
        raise ValueError('SI conformer identities differ')
    weights = [_finite(row['population']) for row in result['populations']]
    if any(w<0 for w in weights) or abs(math.fsum(weights)-1)>1e-12: raise ValueError('SI populations are not normalized')
    atoms = sorted(structure['atoms'],key=lambda a:a['original_id'])
    if [a['original_id'] for a in atoms]!=list(range(1,len(atoms)+1)): raise ValueError('SI atom order changed')
    for i in ids:
        if len(coordinates[i])!=len(atoms) or any(len(c)!=3 for c in coordinates[i]): raise ValueError('SI coordinate dimensions differ')
        for c in coordinates[i]:
            for x in c: _finite(x)
        if opt[i].get('symbols') and opt[i]['symbols']!=[a['element'] for a in atoms]: raise ValueError('SI elements differ')
        if any(_finite(f)<0 for f in opt[i].get('frequencies_cm1',[])): raise ValueError('Imaginary frequency in SI conformer')
    for row in result['populations']:
        _finite(row['G_total_hartree'])
        g = thermal[row['id']].get('G_total_hartree')
        if g is not None and abs(_finite(g)-row['G_total_hartree'])>1e-10: raise ValueError('SI Gibbs energy differs from accepted thermochemistry')
    if result.get('dp4_analysis'): raise ValueError('Completed DP4+ import requires an explicit verified spreadsheet-import operation; it cannot be asserted in result metadata')
    reference = TEMPLATE.read_bytes()
    if _hash(reference)!=TEMPLATE_HASH: raise ValueError('SI reference template checksum mismatch')
    sources = _log_sources(project,opt,sp,thermal,property_rows)
    if result.get('nmr_append'):
        logs = result['nmr_append'].get('property_logs', [])
        if len(logs) != len(ids) or {r['id'] for r in logs} != set(ids):
            raise ValueError('Appended NMR SI property log identities differ')
        for row in logs:
            p = common.project_path(project, row['log'])
            if common.sha256(p) != row['log_sha256']:
                raise ValueError('Appended NMR SI property log changed')
            sources[str(p)] = row['log_sha256']
    if result.get('ecd_append'):
        for branch in result.get('functional_results', []):
            stdout = branch.get('native_receipt', {}).get('stdout')
            if stdout:
                p = common.project_path(project, stdout)
                sources[str(p)] = common.sha256(p)
    # Add accepted sampling and processing outputs to version provenance when present.
    for pattern in ('stages/md/*/md.out','stages/md/run/md.out','stages/gfn0/*/molclus.stdout','stages/gfn2/*/molclus.stdout','stages/post/**/multiwfn.stdout'):
        for source in sorted(project.glob(pattern)):
            p = common.project_path(project,source)
            if p.is_file(): sources[str(p)] = common.sha256(p)
    versions = _versions(sources)
    name = str(cfg.get('name') or project.name)
    safe = re.sub(r'[\x00-\x1f<>:"/\\|?*]+','_',name).strip(' .')[:100] or project.name
    target = folder/(safe+'_'+cfg['workflow'].upper()+'_SI.docx')
    p = target.with_suffix('.provenance.json')
    if versions.get('Shermo') == ['2.3.4'] and target.is_file() and p.is_file():
        # Preserve byte-for-byte regeneration of SIs written before the native
        # multiline header was recognized. New SIs always report the banner.
        previous = common.read_json(p)
        if (previous.get('sources') == sources and 'Shermo' in previous.get('versions_not_found_in_logs', [])
                and previous.get('document_sha256') == common.sha256(target)):
            versions.pop('Shermo')
    with ZipFile(TEMPLATE) as zin:
        xml = E.fromstring(zin.read('word/document.xml')); body = xml.find('w:body',NS)
        # The regenerated body has only core WordprocessingML. Remove the
        # source's compatibility prefix list rather than leave references to
        # namespace declarations that ElementTree is allowed to discard.
        xml.attrib.pop('{http://schemas.openxmlformats.org/markup-compatibility/2006}Ignorable',None)
        original = list(body); base, reference_p, caption, heading = original[0],original[3],original[28],original[31]
        pop_table, coord_table = original[29],original[32]
        for child in original: body.remove(child)
        registry = bibliography.Registry()
        for parts in method_paragraphs(cfg,result,opt,versions): body.append(_paragraph(base,parts,registry))
        body.append(_paragraph(base,['']))
        for n,key,value in registry.entries(): body.append(_paragraph(reference_p,[f'({n}) {value}']))
        # Names are prose only; filesystem labels are normalized separately.
        level = ' // '.join(_route(cfg['methods'][key])[0] for key in ('sp_route','opt_route') if cfg.get('methods',{}).get(key))
        population_caption = _paragraph(caption,[f'Table S1. Gibbs free energies and Boltzmann populations of the retained conformers of {name}'+(f' at the {level} level.' if level else '.')])
        _keep_next(population_caption)
        body.append(population_caption)
        temp = _finite(cfg.get('thermochemistry',{}).get('T_K',298.15))
        rows = [['No','Conformer name','Gibbs free energy (Hartree)',f'Boltzmann population at {temp-273.15:g} °C (%)']]
        for n,row in enumerate(sorted(result['populations'], key=lambda p:p['G_total_hartree']),1):
            rows.append([n,row['id'],f"{row['G_total_hartree']:.8f}",f"{100*row['population']:.3f}"])
        body.append(_table(pop_table,rows,keep_together=len(rows)<=13))
        body.append(_paragraph(base,['Displayed percentages may differ from 100% because of rounding.']))
        if cfg['workflow']=='nmr' and weighted_rows:
            body.append(_paragraph(caption,[f'Table S2. Boltzmann-weighted NMR isotropic shielding constants for {name}. Atom labels follow the original input order.']))
            rows = [['Atom','Nucleus','Isotropic shielding (ppm)','Averaging']]
            for row in weighted_rows:
                members = row.get('atom_ids',[])
                if isinstance(members,str):
                    try: members=json.loads(members)
                    except (ValueError,TypeError): members=[int(x) for x in re.findall(r'\d+',members)]
                if isinstance(members,int):members=[members]
                if not members or any(not isinstance(i,int) or not 1<=i<=len(atoms) for i in members): raise ValueError('SI shielding atom mapping differs')
                rows.append([', '.join(atoms[i-1]['element']+str(i) for i in members),row.get('nucleus',''),f"{_finite(row['weighted_sigma_ppm']):.6f}",row.get('equivalence','')])
            body.append(_table(pop_table,rows))
        hp = _paragraph(heading,[f'Cartesian Coordinates of the Optimized Conformers of {name}'],bold=True)
        ppr = hp.find('w:pPr',NS)
        if ppr is None:ppr=E.Element(_q('pPr'));hp.insert(0,ppr)
        # A source-derived continuous section ending in single-column prose
        # precedes the source's two-column coordinate appendix.
        section_one = deepcopy(original[31].find('w:pPr/w:sectPr',NS));ppr.append(section_one)
        body.append(hp)
        coords = []
        for i in ids:
            coords += [[i+'  Cartesian coordinates (Å)'],['Element','x','y','z']]
            coords += [[atom['element'],*[f'{_finite(x):.6f}' for x in c]] for atom,c in zip(atoms,coordinates[i])]
        body.append(_table(coord_table,coords,coordinate=True))
        body.append(deepcopy(original[33]));body.append(_paragraph(base,['']))
        body.append(deepcopy(original[35]))
        document = E.tostring(xml, encoding='utf-8',xml_declaration=True)
        import io
        output = io.BytesIO()
        with ZipFile(output,'w') as zout:
            for entry in zin.infolist(): zout.writestr(entry, document if entry.filename=='word/document.xml' else zin.read(entry.filename))
    data = output.getvalue();_immutable(target,data)
    provenance = {'complete':True,'neflow_version':__version__,'workflow':cfg['workflow'],
        'template_sha256':TEMPLATE_HASH,'document_sha256':_hash(data),'document':str(target),
        'conformer_ids':ids,'atom_count':len(atoms),'population_sum':math.fsum(weights),
        'methods':cfg.get('methods',{}),'functional_results':[{k:b.get(k) for k in ('id','label','route','curve_csv')} for b in result.get('functional_results',[])],
        'source_provenance':result.get('provenance',{}),'ecd_append':result.get('ecd_append'),
        'nmr_append':result.get('nmr_append'),'sampling_screen':result.get('sampling_screen'),
        'sources':sources,'software_versions_from_logs':versions,
        'versions_not_found_in_logs':[x for x in ('Gaussian','xTB','Molclus','Shermo')+ (('Multiwfn',) if cfg['workflow']=='ecd' else ()) if x not in versions],
        'references':[{'number':n,'key':k,'citation':v} for n,k,v in registry.entries()],
        'dp4_analysis_performed':False,
        'validation':'Accepted scientific sources checked; final visual pagination must be inspected for publication use',
        'preserved_template_parts':[e.filename for e in ZipFile(TEMPLATE).infolist() if e.filename!='word/document.xml']}
    _immutable(p,(json.dumps(provenance,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode('utf-8'))
    return [str(target),str(p)]
