"""This module provides the ``baltic`` input and output functions.

**Notes**

This version of ``baltic`` (v1.0 (Cedar)) contains many API changes from previous versions, and is not backwards-compatible. If you find pieces of documentation that refer to the old API, please let us know and we will try to update them with the next update.


**Attributes**

logger : ``logging.Logger``
    Default logger which will be passed to other ``baltic`` functions.
"""
import re
import json
from io import BytesIO as csio
import logging
import requests
from baltic.baltic import make_tree, make_tree_JSON, TreeParseError
from baltic.bt_utils import calendar_to_decimal_date

logger = logging.getLogger("baltic.io")

__all__ = [
    "load_newick",
    "load_nexus",
    "load_JSON",
    "process_tip_dates",
]

## a quoted Nexus token, with doubled quotes as escapes
_QUOTED_TOKEN = re.compile(r"'((?:[^']|'')*)'|\"((?:[^\"]|\"\")*)\"")


def _read_translate_entries(text):
    """
    Read the ``number name`` entries of a Nexus ``Translate`` block body (without
    the keyword and the final ``;``) into a dict.

    Quoted names may hold any character; unquoted names run to the next ``,`` and
    may contain spaces. Raises :class:`~baltic.baltic.TreeParseError` on anything
    else, so that no tip is silently left untranslated.
    """
    tips = {}
    pos = 0
    while True:
        while pos < len(text) and text[pos].isspace():
            pos += 1
        if pos >= len(text):
            return tips

        key = re.match(r'[^\s,]+', text[pos:])
        if key is None:
            raise TreeParseError(f'Could not read Translate entry at {text[pos:pos+40]!r}')
        pos += key.end()

        while pos < len(text) and text[pos].isspace():
            pos += 1
        quoted = _QUOTED_TOKEN.match(text, pos)
        if quoted:
            quote = quoted.group()[0]
            name = (quoted.group(1) if quote == "'" else quoted.group(2)).replace(quote * 2, quote)
            pos = quoted.end()
            rest = re.match(r'\s*(,|$)', text[pos:])
            if rest is None:
                raise TreeParseError(f'Unexpected text after quoted Translate name {quoted.group()!r}: {text[pos:pos+40]!r}')
            pos += rest.end()
        else:
            end = text.find(',', pos)
            end = len(text) if end == -1 else end
            name = text[pos:end].strip()
            pos = end + 1
        if not name:
            raise TreeParseError(f'Translate entry {key.group()!r} has no name')
        if key.group() in tips:
            raise TreeParseError(f'Translate entry {key.group()!r} appears more than once')
        tips[key.group()] = name


class _TranslateBlock:
    """
    Collect a Nexus ``Translate`` block fed one line at a time, which may span many
    lines or hold several entries per line, and read it with
    :func:`_read_translate_entries` once its closing ``;`` is reached.
    """
    keyword = re.compile(r'(?:^|;)\s*translate\b', re.IGNORECASE) ## at the start of a line, or after e.g. "begin trees;"

    def __init__(self):
        self.tips = {}
        self._text = None ## body of a block that has started but not ended

    def feed(self, line):
        """Read *line*; returns ``True`` if it belonged to a Translate block."""
        if self._text is None:
            match = self.keyword.search(line)
            if match is None:
                return False
            line = line[match.end():]
            self._text = ''
        self._text += line + '\n'

        text = self._text
        quote = None
        pos = 0
        while pos < len(text): ## block ends at the first ; outside quoted names
            char = text[pos]
            if quote is not None:
                if char == quote:
                    if text[pos+1:pos+2] == quote: ## doubled quote is an escape, e.g. 'O''Brien'
                        pos += 1
                    else:
                        quote = None
            elif char in ('"', "'") and (pos == 0 or text[pos-1].isspace() or text[pos-1] == ','):
                quote = char ## a quote opens a name only at the start of a token, so Cote_d'Ivoire is not quoted
            elif char == ';':
                self.tips.update(_read_translate_entries(text[:pos]))
                self._text = None
                break
            pos += 1
        return True

    def close(self):
        """Raise if the file ended inside a Translate block."""
        if self._text is not None:
            raise TreeParseError('Translate block has no closing ";"')

def load_newick(treePath,
                treeType,
                tipRegex=r'\|([0-9\-]+)$',
                dateFmt='%Y-%m-%d',
                variableDate=True,
                absoluteTime=False,
                sortBranches=True,
                setNodes=False):
    """
    Load a tree from a Newick file or file-like object.

    The first ``(`` on a line marks the start of a tree string. Every such line is
    parsed, but only the **last** one is kept, so a file holding several trees
    yields only the final tree; a warning is logged when this happens.

    A path is opened and closed here; a file-like object is read but left open for
    the caller to close.

    **Parameters**

    treePath : str or file-like
        Path to a Newick file or an open handle containing tree text.

    treeType : {'divergence', 'time'}
        Interpretation of branch lengths in the parsed tree.

    tipRegex : str, default=r"\\|([0-9\\-]+)$"
        Regular expression used to extract tip dates from leaf names. Only
        consulted when *absoluteTime* is ``True``.

    dateFmt : str, default="%Y-%m-%d"
        Date format used to parse the value captured by *tipRegex*. Only
        consulted when *absoluteTime* is ``True``.

    variableDate : bool, default=True
        Whether partially specified tip dates should be interpreted as date
        ranges.

    absoluteTime : bool, default=False
        If ``True``, assign absolute times from the tip labels via
        :func:`process_tip_dates`. Note this defaults to ``False`` here but
        ``True`` in :func:`load_nexus`.

    sortBranches : bool, default=True
        If ``True``, sort branches after parsing.

    setNodes : bool, default=False
        If ``True``, propagate absolute times to internal nodes by calibrating
        the tree against the most recent exact tip date. Only valid for
        ``treeType='time'``, and only consulted when *absoluteTime* is ``True``;
        see :func:`process_tip_dates`.

    **Returns**

    :class:`baltic.tree.Tree`
        Parsed tree object, already traversed.

    **Raises**

    AssertionError
        If no line contained a ``(`` and so no tree string was found. (The
        message mentions a regular expression, but this loader does not use one
        to find the tree.)

    **Examples**

    >>> import io
    >>> import baltic as bt
    >>> handle = io.StringIO("((A:1.0,B:1.5):0.5,C:2.0);")
    >>> ll = bt.io.load_newick(handle, treeType="divergence")
    >>> len(ll.get_external())
    3
    """
    ll = None
    treeCount = 0

    handle = open(treePath, 'r', encoding='utf-8') if isinstance(treePath, str) else treePath ## explicit, or Windows reads UTF-8 names like São_Paulo as SÃ£o_Paulo

    for line in handle:
        l = line.strip('\n')
        if '(' in l:
            treeStringStart = l.index('(')
            ll = make_tree(l[treeStringStart:], treeType) ## send tree string to make_tree function
            treeCount += 1
            logger.debug('Identified tree string')

    assert ll, 'Regular expression failed to find tree string'
    if treeCount > 1:
        logger.warning(f'{treeCount} trees found; only the last one was kept.')

    if sortBranches: ll.sort_branches() ## traverses tree, sorts branches, draws tree

    if absoluteTime:
        process_tip_dates(tree=ll, tipRegex=tipRegex, dateFmt=dateFmt, variableDate=variableDate, setNodes=setNodes)

    if isinstance(treePath, str):
        handle.close()

    ll.traverse_tree() ## traverse tree
    return ll

def load_nexus(treePath,
                treeType,
                tipRegex=r'\|([0-9\-]+)$',
                dateFmt='%Y-%m-%d',
                treestringRegex=r'^\s*tree\s+[^\s=]+\s*=',
                variableDate=True,
                absoluteTime=True,
                sortBranches=True,
                setNodes=None):
    """
    Load a tree from a Nexus file or file-like object.

    Every line matching *treestringRegex* is parsed, but only the **last** tree is
    kept, and a warning is logged if there was more than one. To iterate over the
    trees in a BEAST posterior file, use
    :func:`baltic.samogitia.posterior_tree_iterator` instead.

    Tips are renamed from their Nexus numbers using the ``Translate`` block, and the
    mapping is kept on the tree as ``tipMap``. The block may span several lines or
    hold several entries per line; quoted names may contain any character, and an
    entry that can't be read raises :class:`~baltic.baltic.TreeParseError`. As in the Nexus standard, keywords
    (``tree``, ``Translate``, ``Dimensions``) are matched case-insensitively, so files
    written by MrBayes (``translate``) and TreeTime/Biopython (``Tree tree1=``) load.

    .. note::

       Tips whose names end in ``_ancestor_taxon``, produced by travel-aware
       phylogeographic analyses, are removed after parsing and the tree rebuilt with
       :meth:`baltic.tree.Tree.reduce_tree`, which leaves a multitype tree. A
       warning is logged when this happens. In practice this only completes with
       ``absoluteTime=False``, because such tip names put the date before the
       suffix and so fail *tipRegex*, which raises in :func:`process_tip_dates`
       first.

    A path is opened and closed here; a file-like object is read but left open for
    the caller to close.

    **Parameters**

    treePath : str or file-like
        Path to a Nexus file or an open handle containing Nexus content.

    treeType : {'divergence', 'time'}
        Interpretation of branch lengths in the parsed tree.

    tipRegex : str, default=r"\\|([0-9\\-]+)$"
        Regular expression used to extract tip dates from translated tip names.
        Every tip must match it when *absoluteTime* is ``True``.

    dateFmt : str, default="%Y-%m-%d"
        Date format used to parse the value captured by *tipRegex*.

    treestringRegex : str, default=r"^\\s*tree\\s+[^\\s=]+\\s*="
        Regular expression used to identify the tree line in the Nexus file. It is
        matched case-insensitively. The default accepts any tree name, e.g.
        ``tree STATE_0 =``, ``tree con_50_majrule =`` or ``Tree tree1=``.

    variableDate : bool, default=True
        Whether partially specified tip dates should be interpreted as date
        ranges.

    absoluteTime : bool, default=True
        If ``True``, assign absolute times from the tip labels via
        :func:`process_tip_dates`. Note this defaults to ``True`` here but
        ``False`` in :func:`load_newick`.

    sortBranches : bool, default=True
        If ``True``, sort branches after parsing.

    setNodes : bool or None, default=None
        Whether to propagate absolute times to internal nodes, passed on to
        :func:`process_tip_dates`. ``None`` does so for ``treeType='time'`` and
        dates only the tips for ``treeType='divergence'``; ``True`` with a
        divergence tree raises :class:`ValueError`. Only consulted when
        *absoluteTime* is ``True``.

    **Returns**

    :class:`baltic.tree.Tree`
        Parsed tree object, already traversed.

    **Raises**

    AssertionError
        If no line matched *treestringRegex*.

    KeyError
        Via :func:`process_tip_dates`, if any tip name fails *tipRegex* while
        *absoluteTime* is ``True``.

    ValueError
        Via :func:`process_tip_dates`, if *setNodes* is ``True`` for a
        divergence tree.

    **Examples**

    >>> import io
    >>> import baltic as bt
    >>> nexus = io.StringIO(
    ...     "#NEXUS\\n"
    ...     "Begin trees;\\n"
    ...     "Translate\\n"
    ...     "    1 A|2020-01-01,\\n"
    ...     "    2 B|2020-02-01;\\n"
    ...     "tree TREE1 = [&R] (1:0.1,2:0.2);\\n"
    ...     "End;\\n"
    ... )
    >>> ll = bt.io.load_nexus(nexus, treeType="time")
    >>> sorted(tip.name for tip in ll.get_external())
    ['A|2020-01-01', 'B|2020-02-01']
    """
    translate = _TranslateBlock()
    tip_num = 0
    treeCount = 0
    ll = None

    handle = open(treePath, 'r', encoding='utf-8') if isinstance(treePath, str) else treePath ## explicit, or Windows reads UTF-8 names like São_Paulo as SÃ£o_Paulo

    for line in handle:
        l = line.strip('\n')

        match = re.search(r'Dimensions\s+ntax\s*=\s*([0-9]+)',l,re.IGNORECASE)
        if match:
            tip_num = int(match.group(1))
            logger.debug(f'File should contain {tip_num} taxa')

        if translate.feed(l): ## Translate block (BEAST: Translate, MrBayes: translate), possibly over several lines
            continue

        match = re.search(treestringRegex,l,re.IGNORECASE)
        if match:
            treeString_start = l.index('(')
            ll = make_tree(l[treeString_start:], treeType) ## send tree string to make_tree function
            treeCount += 1
            logger.debug('Identified tree string')

    translate.close()
    tips = translate.tips

    assert ll,'Failed to find tree string using regular expression'
    if treeCount > 1:
        logger.warning(f'{treeCount} trees found; only the last one was kept. To work through every tree, use baltic.samogitia.posterior_tree_iterator.')

    if sortBranches: ll.sort_branches() ## traverses tree, sorts branches, draws tree

    if len(tips) > 0:
        ll.rename_tips(tips) ## renames tips from numbers to actual names
        ll.tipMap = tips
    if absoluteTime:
        process_tip_dates(tree = ll, tipRegex = tipRegex, dateFmt = dateFmt, variableDate = variableDate, setNodes = setNodes)

    if isinstance(treePath,str):
        handle.close()

    if any(k.name.endswith('_ancestor_taxon') for k in ll.get_external()):
        ancestorTaxa = [k for k in ll.get_external() if k.name.endswith('_ancestor_taxon')]
        regularTaxa = [k for k in ll.get_external() if k.name.endswith('_ancestor_taxon') == False]

        logger.warning(f"{len(ancestorTaxa)} ancestral taxa ('_ancestor_taxon' suffix) from travel-aware phylogeographic analysis detected. They will be removed whilst preserving phylogenetic relationships, resulting in a multitype tree.")

        ll = ll.reduce_tree(regularTaxa)

    ll.traverse_tree() ## traverse tree
    return ll

def load_JSON(jsonObject, treeType, jsonTranslation=None, sort=True, stats=True):
    """
    Load a ``baltic`` tree from an Auspice-style JSON source.

    **Parameters**

    jsonObject : str or dict
        Local path, Nextstrain URL, or already loaded JSON object. A string
        containing ``nextstrain.org`` is fetched over the network with
        ``requests``; any other string is treated as a local path.

    treeType : {'divergence', 'time'}
        Interpretation of branch lengths in the parsed tree.

    jsonTranslation : dict, optional
        Mapping from ``baltic`` attribute names to JSON keys or callables.

    sort : bool, default=True
        If ``True``, sort branches after parsing.

    stats : bool, default=True
        If ``True``, print tree statistics after parsing via
        :meth:`baltic.tree.Tree.treeStats`.

    **Returns**

    tuple[:class:`baltic.tree.Tree`, dict]
        Parsed tree and the JSON's ``meta`` block. A top-level ``root_sequence``
        key, if present, is folded into the returned metadata.

    **Raises**

    AssertionError
        If *treeType* is neither ``"divergence"`` nor ``"time"``.

    **Examples**

    >>> import baltic as bt
    >>> auspice = {
    ...     "meta": {"colorings": []},
    ...     "tree": {
    ...         "name": "root",
    ...         "node_attrs": {"div": 0.0},
    ...         "children": [
    ...             {"name": "A", "node_attrs": {"div": 1.0}},
    ...             {"name": "B", "node_attrs": {"div": 1.2}},
    ...         ],
    ...     },
    ... }
    >>> ll, meta = bt.io.load_JSON(auspice, treeType="divergence", stats=False)
    >>> sorted(tip.name for tip in ll.get_external())
    ['A', 'B']
    >>> meta["colorings"]
    []
    """

    assert treeType in ['divergence', 'time'], f"Unrecognised treeType {treeType}. Must be 'divergence' or 'time'."

    logger.debug('Reading JSON')

    if isinstance(jsonObject, str): ## string provided - either nextstrain URL or local path
        if 'nextstrain.org' in jsonObject: ## nextsrain.org in URL - request it
            logger.debug('Assume URL provided, loading JSON from nextstrain.org')

            auspice_json = json.load(csio(requests.get(jsonObject).content))
        else: ## not nextstrain.org URL - assume local path to auspice v2 json
            logger.debug('Loading JSON from local path')
            with open(jsonObject, encoding='utf-8') as json_data: ## JSON files are UTF-8
                auspice_json = json.load(json_data)
    else: ## not string, assume auspice v2 json object given
        logger.debug('Loading JSON from object given')
        auspice_json = jsonObject

    json_meta = auspice_json['meta']
    if 'root_sequence' in auspice_json:
        json_meta['root_sequence'] = auspice_json['root_sequence'] ## transfer root sequence attribute to meta (by default it's a top level key in auspice json: {version, meta, tree, root_sequence})

    json_tree = auspice_json['tree']

    def _json_attr_value(branch, key):
        value = None
        if key in branch.traits:
            value = branch.traits[key]
        elif 'node_attrs' in branch.traits and key in branch.traits['node_attrs']:
            value = branch.traits['node_attrs'][key]
        elif 'branch_attrs' in branch.traits and key in branch.traits['branch_attrs']:
            value = branch.traits['branch_attrs'][key]

        if isinstance(value, dict) and 'value' in value:
            return value['value']
        return value

    if jsonTranslation is None:
        jsonTranslation = {'name': 'name', 'absoluteTime': 'num_date', 'height': 'div'}
        root_attrs = json_tree.get('node_attrs', {})
        if treeType == 'divergence':
            if 'div' in root_attrs:
                jsonTranslation['height'] = 'div'
            elif 'length' in root_attrs:
                jsonTranslation['height'] = lambda k: (k.parent.height if k.parent and k.parent.height is not None else 0.0) + (_json_attr_value(k, 'length') or 0.0)
            elif 'height' in root_attrs:
                jsonTranslation['height'] = 'height'

    assert 'name' in jsonTranslation, f"jsonTranslation dict missing translation for baltic leaf attribute 'name' (default expectation: 'name': 'name')."

    if treeType == 'divergence':
        assert 'height' in jsonTranslation, f"jsonTranslation dict missing translation for baltic branch attribute 'height' (default expectation: 'height': 'div')."
    elif treeType == 'time':
        assert 'absoluteTime' in jsonTranslation, f"jsonTranslation dict missing translation for baltic branch attribute 'absoluteTime' (default expectation: 'absoluteTime': 'num_date')."

    ll = make_tree_JSON(json_tree, jsonTranslation, treeType=treeType)

    logger.debug('Setting baltic traits from JSON')
    for k in ll.Objects: ## make node attributes easier to access
        for key in k.traits['node_attrs']:
            if isinstance(k.traits['node_attrs'][key], dict):
                if 'value' in k.traits['node_attrs'][key]:
                    k.traits[key] = k.traits['node_attrs'][key]['value']
                if 'confidence' in k.traits['node_attrs'][key]:
                    k.traits[f'{key}_confidence'] = k.traits['node_attrs'][key]['confidence']
            elif key == 'div':
                k.traits['divergence'] = k.traits['node_attrs'][key]

    for attr in jsonTranslation: ## iterate through attributes in json_translation
        for k in ll.Objects: ## for every branch
            if isinstance(jsonTranslation[attr], str):
                if jsonTranslation[attr] in k.traits:
                    setattr(k, attr,k.traits[jsonTranslation[attr]]) ## set attribute value for branch
                elif 'node_attrs' in k.traits and jsonTranslation[attr] in k.traits['node_attrs']:
                    setattr(k,attr, k.traits['node_attrs'][jsonTranslation[attr]])
                elif 'branch_attrs' in k.traits and jsonTranslation[attr] in k.traits['branch_attrs']:
                    setattr(k,attr, k.traits['branch_attrs'][jsonTranslation[attr]])
                else:
                    pass
                    # raise KeyError(f'String attribute {jsonTranslation[attr]} not found in JSON') ## since baltic objects are 'time' or 'divergence', baltic-exported JSONs will be missing one or the other and will raise an error here
            elif callable(jsonTranslation[attr]):
                setattr(k, attr, jsonTranslation[attr](k)) ## set attribute value with a function for branch
            else:
                raise AttributeError(f'Attribute {jsonTranslation[attr]} neither string nor callable')

    if treeType == 'divergence':
        branchUnit = 'height'
    elif treeType == 'time':
        branchUnit = 'absoluteTime'

    for k in ll.Objects: ## iterate over all branches
        curBranch = getattr(k, branchUnit) ## get parameter for this branch
        parBranch = getattr(k.parent, branchUnit) ## get parameter for parental branch
        k.length = curBranch - parBranch if curBranch is not None and parBranch is not None else 0.0 ## difference between current and parent is branch length (or, if parent unavailabel it's 0)

    logger.debug('Traversing and drawing tree')

    ll.traverse_tree()
    ll._assign_tree_coordinates()

    if stats:
        ll.treeStats() ## initial traversal, checks for stats
    if sort:
        ll.sort_branches() ## traverses tree, sorts branches, draws tree

    cmap={}
    for colouring in json_meta['colorings']:
        if colouring['type'] == 'categorical' and 'scale' in colouring:
            cmap[colouring['key']] = {}
            for entry in colouring['scale']:
                key, value = entry
                cmap[colouring['key']][key] = value
    setattr(ll, 'cmap', cmap)

    return ll, json_meta


def process_tip_dates(tree, tipRegex, dateFmt, variableDate, setNodes=None):
    """
    Extract sampling dates from tip labels and assign absolute times.

    Called by :func:`load_newick` and :func:`load_nexus` when ``absoluteTime`` is
    set. Only dates that resolve to an exact day contribute to the tree's time
    calibration; partially specified dates still get an uncertainty range through
    :meth:`baltic.tree.Tree._assign_date_uncertainty`.

    .. warning::

       Every tip must match *tipRegex*. A tip that does not is logged as a warning
       but is **not** skipped: the function goes on to index it and raises
       :class:`KeyError` with just the tip name. Undated tips therefore need
       ``absoluteTime=False`` at load time rather than being tolerated here.

    **Parameters**

    tree : :class:`baltic.tree.Tree`
        Tree whose external branches should be inspected.

    tipRegex : str
        Regular expression used to capture the date token from each tip name.

    dateFmt : str
        Date format used to parse the captured token.

    variableDate : bool
        Whether partially specified dates should be interpreted with
        uncertainty ranges.

    setNodes : bool or None, default=None
        If ``True``, assign absolute times to internal nodes as well as tips, by
        calibrating the whole tree against the most recent exact tip date. This
        needs branch lengths in units of time, so it is only valid for a tree
        with ``treeType='time'``. If ``False``, only tips receive an
        ``absoluteTime``, taken from their own parsed date. ``None`` means
        ``True`` for time trees and ``False`` for divergence trees.

    **Returns**

    None
        The tree's branches are modified in place.

    **Raises**

    AssertionError
        If no tip name yielded a date, with a message naming the regex and format
        that were tried.

    ValueError
        If *setNodes* is ``True`` and the tree's ``treeType`` is not ``'time'``:
        divergence heights are in substitutions per site, not years, so they
        cannot place nodes in time.

    KeyError
        If some, but not all, tip names matched *tipRegex* (see the warning above).

    **Examples**

    >>> import baltic as bt
    >>> ll = bt.make_tree("((A|2020-01-01:0.1,B|2020-02-01:0.2):0.3,C|2020-03-01:0.4);", treeType="divergence")
    >>> ll.sort_branches()
    >>> bt.io.process_tip_dates(ll, tipRegex=r"\\|([0-9\\-]+)$", dateFmt="%Y-%m-%d", variableDate=True, setNodes=False)
    >>> all(tip.absoluteTime is not None for tip in ll.get_external())
    True
    """
    if setNodes is None:
        setNodes = tree.treeType == 'time'
    elif setNodes and tree.treeType != 'time':
        raise ValueError(f"setNodes=True needs a tree with treeType='time', got treeType={tree.treeType!r}: its branch lengths are not in units of time, so only tips can be dated. Use setNodes=False or None.")

    tipDates = []
    tipNames = []
    tipDateUncertainties = {}
    for k in tree.get_external():
        tipNames.append(k.name)
        match = re.search(tipRegex, k.name)
        if match:
            date = calendar_to_decimal_date(match.group(1), fmt = dateFmt, variable = variableDate)
            if variableDate and (date[1][1] - date[1][0]) == 0: ## only keep dates that are certain for setting absolute time
                tipDates.append(date[0]) ## date will be tuple of (date, (dateMin,dateMax)) if variableDate == True
            elif variableDate == False:
                tipDates.append(date)

            tipDateUncertainties[k.name] = calendar_to_decimal_date(match.group(1), fmt = dateFmt, variable = True) ## logic around here might need more thinking
        else:
            logger.warning(f"Collection date of leaf {k.name} was not captured by regex {tipRegex}.")

    assert len(tipDates) > 0, f'Regular expression failed to find tip dates in tip names, review regex pattern or set absoluteTime option to False.\nFirst tip name encountered: {tipNames[0]}\nDate regex set to: {tipRegex}\nExpected date format: {dateFmt}'

    if setNodes:
        tree.set_absolute_time(max(tipDates))
    else:
        for k in tree.get_external():
            mean, interval = tipDateUncertainties[k.name]
            k.absoluteTime = mean

    if variableDate:
        tree._assign_date_uncertainty(tipDateUncertainties)
