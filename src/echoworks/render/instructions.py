"""What the bench does after the instrument stops: the reaction, the mix, the incubation.

The picklist is what the ECHO eats and the wells report is what a person reads at the plate.
This is the third document and it carries what somebody has to **know** rather than what
they have to look up: what is missing from this plate, what the reaction is made of, how
much mix to make, and how long to leave it.

**It takes an ``EchoPolicy``, not an order.** It reads volumes and reagents off the
constants that dosed the plate, which are in the run's lock -- so it renders a recorded
number rather than a second copy of one. Deferring them to "the ECHO worksheet and the lab
protocol" left them in neither: a picklist is five columns with nowhere to put a reagent or
an incubation.

**The incubation is the one thing not read off the policy**, and that is deliberate. It is
not a transfer constant: nothing doses from it and the instrument never sees it. It is also
per construct rather than per plate -- a single insert wants twenty minutes and a
four-fragment assembly wants hours -- so a plate carrying both would be wrong at one of
them whatever a config said. It is rendered from this plate's own fragment counts instead.

## Where it stops, and the one thing a caller may add

It ends at the incubation. It is not the sheet the cloning is run from, so a per-construct
reaction table here would be a second copy of the destination map, and a deduplicated-well
listing would be commentary on an order rather than a step.

``extra`` is appended verbatim after the incubation, and exists for the one kind of thing
this package cannot know about: a manual step that is not on the instrument at all. The
campaign this came from has one -- a hand digest of a single eBlock, where doing it to the
wrong tube destroys DNA that was paid for -- and nothing else that run writes says it. A
caller passes the rendered lines; nothing here interprets them."""

from __future__ import annotations

from typing import TYPE_CHECKING, List, Mapping, Optional, Sequence

from .. import echo as echo_mod

if TYPE_CHECKING:                       # `plates` imports nothing from `render`, so a
    from ..plates import PassStep       # runtime import would work; this keeps it one way.




#: The lab SOP's incubation ladder, as ``(fragments in the construct, at 37 °C)``, longest
#: match wins. Transcribed from the shared GGA SOP: "20 minutes for single insert
#: reactions", "for multi-component reactions incubate longer (at least 1-2h)", "for >2
#: fragments increase incubation time to as long as possible e.g. 4h".
#:
#: **It is a table and not one number because it cannot be one number.** A plate carries
#: constructs of several fragment counts -- r09 carries one, three and four at once -- and
#: an incubation pinned in a config was correct for whichever of them it was written for.
#: The SOP gives no fragment count at which overnight starts, so none is invented here; the
#: prose beside the table carries "consider overnight" exactly as the SOP hedges it.
_INCUBATION_LADDER = ((1, "20 min"), (2, "1–2 h"), (3, "4 h or longer"))



def _incubation_for(fragments: int) -> str:
    """What the ladder says for a construct of this many fragments."""
    answer = _INCUBATION_LADDER[0][1]
    for least, guidance in _INCUBATION_LADDER:
        if fragments >= least:
            answer = guidance
    return answer



def _incubation_section(sizes: Mapping[int, int]) -> List[str]:
    """How long to incubate, derived from what this plate actually carries.

    **This used to be a `cycling:` block in the config and it was in the
    wrong place twice.** Nothing dosed from it, nothing refused on it and the ECHO never saw
    it -- a person sets a block by hand -- so it was the one entry on a class of transfer
    constants that was not one. And being plate-wide, it could not be right: it read 20
    minutes, which is the SOP's figure for a SINGLE-INSERT reaction, while 30 of the r09
    plate's 37 reactions are three- and four-fragment assemblies the same SOP gives four
    hours. A number that is wrong for most of the rows it governs is not a default.

    So it is rendered, not configured, and rendered from ``sizes`` -- the plate's own
    histogram of fragments per construct. The reason a table is printed rather than a single
    answer is the reason the config value failed: **the plate runs one program and the
    constructs on it do not want the same one**, so the person setting the block has to see
    both the ladder and which row governs. Under-incubating a four-piece assembly does not
    announce itself -- it comes back as empty wells, which read as bad DNA.
    """
    if not sizes:
        return []
    worst = max(sizes)
    lines = ["## Assembly and incubation", "",
             "**37 °C, and the plate runs one program — so it is set by the construct with "
             "the most fragments, not the typical one.** Optionally inactivate afterwards at "
             "60 °C for 5 min; either way the plate goes back on ice before cells are added.",
             "", "| fragments in the construct | at 37 °C | on this plate |",
             "|---|---|---|"]
    for size in sorted(sizes):
        governs = " ← **sets the program**" if size == worst else ""
        lines.append(f"| {size} | {_incubation_for(size)} | {sizes[size]} construct(s)"
                     f"{governs} |")
    lines += ["", f"**So: {_incubation_for(worst)}**, for every well on the plate — the "
              f"shorter incubations above are what those constructs would want alone, not "
              f"what they get here. Over-incubating a one-fragment reaction costs nothing.",
              ""]
    if worst > 3:
        lines += ["The SOP puts no number on where overnight starts, only \"for even more "
                  "frags, consider incubating o/n\". At " + str(worst) + " fragments that "
                  "is worth considering, and it is a bench call rather than one this file "
                  "can make.", ""]
    return lines



def _resolved_chemistry_section(policy, plan, enzymes: Sequence[str]) -> List[str]:
    """Keep actual draw and reaction volumes together, keyed by source well.

    Two mixes can share both backbone and enzyme yet serve different volumes.
    Listing the nominal recipe in that case would label both wells the same.
    """
    lines = [
        "## Reaction chemistry", "",
        f"**Resuspend every eBlock in {policy.resuspension_ul:g} µL.** "
        "For previously resuspended stocks, check the recorded volume.", "",
        f"Each reaction in the {policy.destination_plate_type} targets "
        f"**{policy.insert_fmol:g} fmol per fragment** and "
        f"**{policy.vector_fmol:g} fmol of backbone**. The DNA targets are fixed "
        "across volumes. Buffer and enzyme amounts follow each well's final volume.",
        "",
        "Master mix per reaction (µL). Match the mix source to the destination map.",
        "",
        f"| source | backbone | reactions | final µL | mix draw µL | "
        f"{policy.buffer_stock_x:g}x buffer | enzyme | T4 ligase | backbone + water | glycerol |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for well in plan.wells:
        if well.is_water:
            continue
        volume = policy.at_volume(well.reaction_ul)
        enzyme = well.enzyme
        draw = well.draw_ul / well.reactions
        lines.append(
            f"| {well.at} | {well.vector} | {well.reactions} | {well.reaction_ul:g} | "
            f"{draw:g} | {volume.buffer_ul:.3f} | {volume.assembly_product(enzyme)} "
            f"{volume.assembly_ul(enzyme):.3f} | {volume.t4_ligase_ul:.3f} | "
            f"{draw - volume.mm_fixed_ul(enzyme):.3f} | "
            f"{volume.mix_glycerol_pct(draw, enzyme):.1f}% |")
    return lines + [""] + _transfer_notes(policy, enzymes, None)


def _chemistry_section(policy, enzymes: Sequence[str],
                       mix_nl: Optional[float] = None) -> List[str]:
    """The mix and the enzymes, from the same ``EchoPolicy`` the picklist was dosed from --
    every number read, none chosen here. The incubation is NOT here; it depends on the
    plate rather than on the policy, and ``_incubation_section`` says why.

    ``mix_nl`` is the per-reaction mix volume and comes from the plate rather than the
    policy: it is ``reaction_ul`` minus the padded insert, so it is only known once every
    fragment has been dosed. This single number describes a uniform plate.
    Plates with per-destination volumes use ``_resolved_chemistry_section``.

    The three fixed components are derived from ``reaction_ul`` rather than pinned, so this
    table follows a change of reaction volume instead of silently keeping 2 uL doses.

    **The resuspension volume leads, because every fragment transfer is downstream of it.**
    A tube's concentration is its vendor yield over ``resuspension_ul``, so that one number
    sets every insert dose in the picklist -- and it was the only quantity the reader had to
    supply that no bench-facing file stated. It reached ``config.lock.yaml`` and stopped
    there, which is a number recorded rather than communicated: resuspend the same plate
    into 50 uL and every insert is dosed 20% short, the reactions still cycle, and nothing
    downstream reads as wrong. It is an imperative rather than a note for that reason.
    """
    lines = ["## Reaction chemistry", "",
             f"**Resuspend every eBlock in {policy.resuspension_ul:g} µL.** Each tube's "
             f"concentration is its vendor yield over that volume, and it is what every "
             f"fragment transfer volume in the picklist was computed from — a different "
             f"volume mis-doses the whole plate in proportion, silently.", "",
             f"Reaction **{policy.reaction_ul} µL** in a {policy.destination_plate_type}, "
             f"dosed at **{policy.insert_fmol:g} fmol per fragment** and "
             f"**{policy.vector_fmol:g} fmol of backbone** "
             f"({policy.vector_ratio:g}:1 insert:vector). Every construct is topped up to "
             f"the plate's largest insert with water, so the mix below is the same for "
             f"every reaction.", ""]
    # ONE TABLE PER ASSEMBLY ENZYME ON THE PLATE, and on every plate so far that is one
    # table spelled exactly as before. The enzyme belongs to the backbone, so a plate mixing
    # backbones may be mixing enzymes -- and the volume differs with the stock activity, so
    # a single "BsaI-HFv2 | 0.120" row would be a number that is right for some of the
    # reactions on the plate.
    for enzyme in enzymes:
        heading = "Master mix, per reaction" if len(enzymes) == 1 \
            else f"Master mix for a **{enzyme}** backbone, per reaction"
        if mix_nl is None:
            lines += [f"{heading} — buffer and enzymes:", ""]
        else:
            lines += [f"{heading} — **{mix_nl / 1000:.3f} µL** total:", ""]
        lines += ["| component | µL |", "|---|---|",
                  f"| {policy.buffer_stock_x:g}x T4 ligase buffer | {policy.buffer_ul:.3f} |",
                  f"| {policy.assembly_product(enzyme)} | "
                  f"{policy.assembly_ul(enzyme):.3f} |",
                  f"| T4 ligase | {policy.t4_ligase_ul:.3f} |"]
        if mix_nl is not None:
            lines.append(f"| backbone + water | "
                         f"{mix_nl / 1000 - policy.mm_fixed_ul(enzyme):.3f} |")
        lines.append("")
    return lines + _transfer_notes(policy, enzymes, mix_nl)


def _transfer_notes(policy, enzymes: Sequence[str], mix_nl: Optional[float]) -> List[str]:
    lines = []
    # Only the reagents this plate actually uses. The block may carry stocks for enzymes no
    # backbone here names, and listing those reads as a shopping list for a different plate.
    wanted = set(enzymes) | {"t4_ligase"}
    for name, entry in sorted((policy.reagents or {}).items()):
        if name in wanted and isinstance(entry, dict) and entry.get("neb"):
            lines.append(f"- **{entry.get('product') or name}**: NEB {entry['neb']}"
                         + (f", {entry['u_per_ul']} U/µL" if entry.get("u_per_ul") else ""))
    lines.append("")
    lines += [f"Transfers are acoustic: {policy.droplet_nl:g} nL droplets, "
              f"`{policy.fluid_calibration}`.", ""]
    if mix_nl is not None:
        # Two lines, because the number a person acts on is the LOAD and the number that
        # explains it is the glycerol. Stating only the second reads as trivia; stating only
        # the first reads as an arbitrary margin, which is how the flat 5 µL that preceded
        # it survived being 0.79 µL short of what the mix wells actually needed.
        mix_ul = mix_nl / 1000.0
        spread = ", ".join(
            f"{policy.mix_glycerol_pct(mix_ul, e):.1f}%"
            + (f" ({e})" if len(enzymes) > 1 else "") for e in enzymes)
        worst = max(policy.glycerol_dead_ul(mix_ul, e) for e in enzymes)
        lines += [
            f"The enzymes are in {policy.enzyme_glycerol_pct:g}% glycerol, so this "
            f"**{mix_ul:.3f} µL mix is {spread} glycerol** — thicker than the aqueous "
            f"fluid `{policy.fluid_calibration}` assumes, and it cannot be drawn as far "
            f"down a well. Every mix well below is therefore loaded with up to "
            f"**{worst:.2f} µL** more than its draws and dead "
            f"volume, so the last transfer out of it is still above the survey threshold.",
            "",
            "**No transfer volume is corrected** — the correction is dead volume in the "
            "source well, not a change to a droplet. It is the lab worksheet's own "
            "`0.49·g − 0.008·g²`, and the water well does not get it.", ""]
    return lines



def _mix_recipe_section(policy, recipes: Sequence["echo_mod.RecipeRow"]) -> List[str]:
    """One tube recipe per formulation, then the source-well aliquots to load.

    ``echo.preparation_rows`` owns pooling, excess and ingredient rounding for both
    Markdown and PDF. Keeping the two tables separate prevents a tube preparation from
    being mistaken for the amount that belongs in a single ECHO source well.
    """
    preparations = echo_mod.preparation_rows(recipes, policy.preparation_excess_pct)
    lines = ["## Master mix — what to make", "",
             "Prepare each listed master mix once in one tube, mix, then aliquot the "
             "amounts in the loading table. Ingredient volumes are µL.", "",
             f"Preparation includes **{policy.preparation_excess_pct:g}% excess** above "
             "the total source-well loads for preparation and pipetting losses. Leave "
             "the excess in the tube; do not add it to the listed well loads. Each well's "
             f"load already includes **{policy.min_working_ul:g} µL dead volume + its "
             "headroom + its draws**.", "",
             f"| tube | contents | rxns | prepare | water | {policy.buffer_stock_x:g}x buffer "
             f"| vector | enzyme | T4 ligase |",
             "|---|---|---|---|---|---|---|---|---|"]
    tube_for = {}
    for index, row in enumerate(preparations, 1):
        tube = f"MM{index}"
        tube_for.update((well.at, tube) for well in row.wells)
        cells = [value if key != "enzyme" else f"{what} {value}"
                 for key, what, value in row.components()]
        lines.append(f"| {tube} | {row.contents()} | {row.reactions} "
                     f"| {row.prepare_ul:.2f} | " + " | ".join(cells) + " |")
    lines += ["", "### Load the source wells", "",
              "| well | contents | load µL |", "|---|---|---|"]
    for row in recipes:
        contents = "water" if row.is_water else f"{tube_for[row.at]} ({row.vector})"
        lines.append(f"| {row.at} | {contents} | {row.load_ul:.2f} |")
    lines += [""]
    unpinned = sorted({row.vector for row in recipes if row.unpinned})
    if unpinned:
        # Reported rather than skipped: a missing row here reads as a well that needs
        # nothing loaded into it.
        lines += [f"No pinned backbone map for {', '.join(unpinned)}, so its "
                  f"vector and water split cannot be computed here — see "
                  f"the backbone's own entry.", ""]
    return lines



def _undelivered_section(undelivered: Optional[Mapping[str, Sequence[str]]]) -> List[str]:
    """Constructs this plate does not carry, because an eBlock they need never arrived.

    **First, above everything else, and stated as constructs rather than as tubes.** The
    tube is what failed; the construct is what a person then cannot find, and every other
    section here is silent about it by construction -- a dropped construct has no reaction
    row, no destination and no source wells, which reads exactly like a plate that was
    always this size. `relayout._refuse_lost_failures` refuses a rebuild that lost this.

    ``undelivered`` maps one missing tube to the constructs it took with it.

    Rendered only by a relayout: `write_order` describes DNA nobody has bought yet, and
    nothing has had a chance to fail.
    """
    if not undelivered:
        return []
    # Keyed by TUBE, not by construct. One eBlock takes every construct that shares its
    # well -- twelve, at the worst well of the r09 plate -- and a construct-keyed table
    # then reprints the same long tube name once per casualty. This way the fan-out is the
    # thing the table shows, which is also the thing worth deciding a re-order from.
    lost = sorted({label for group in undelivered.values() for label in group})
    lines = ["## Not delivered", "",
             f"**{len(undelivered)} ordered eBlock(s) did not arrive, so {len(lost)} "
             f"construct(s) are not on this plate.** Nothing below names them: no reaction "
             f"was set up, their destination wells are left empty, and they will not appear "
             f"in the sequencing results.", "",
             "| missing eBlock | constructs it takes with it |", "|---|---|"]
    for tube in sorted(undelivered):
        lines.append(f"| {tube} | {', '.join(sorted(undelivered[tube]))} |")
    lines.append("")
    return lines



def _passes_section(steps: Sequence["PassStep"]) -> List[str]:
    """How to run a picklist that spans more than one source plate.

    **Silent for a one-plate plate**, which is nearly every plate: a heading saying "run the
    one run" is a step somebody has to read past, and a document with steps that do not
    matter is one whose steps stop being read.

    The paragraph a bench actually needs is the last one. The mix is drawn on the final
    pass, so a run stopped halfway leaves wells holding fragments and nothing that can cut
    or ligate them -- dead, not short. That is a property to know rather than to check,
    because the way it fails is by somebody deciding a half-run plate is worth cycling.
    """
    steps = list(steps)
    if len(steps) < 2:
        return []
    lines = ["## Two-pass run" if len(steps) == 2 else f"## {len(steps)}-pass run", "",
             f"The reactions on this plate draw from {len(steps)} source plates, so the "
             f"picklist is {len(steps)} runs with a plate swap between them. **The "
             f"destination plate stays on the deck throughout** — it is the same reaction "
             f"plate every pass writes into, and only the source plate changes.", "",
             "| pass | source plate | transfers | wells touched | reagents |",
             "|---|---|---|---|---|"]
    for i, step in enumerate(steps, start=1):
        lines.append(f"| {i} | `{step.plate}` | {step.transfers} | {step.reactions} | "
                     f"{'master mix + water' if step.loads_reagents else 'none — fragments only'} |")
    lines += ["",
              "Run all passes in the listed order. **Each reaction receives master mix on "
              "its own last pass.** Some wells may be complete before the final plate swap.",
              "",
              "Seal the destination plate between passes and swap promptly.",
              ""]
    return lines


def render(policy, fragment_counts: Mapping[int, int], base: str, plan, mix_nl: Optional[float],
           recipes: Sequence["echo_mod.RecipeRow"],
           undelivered: Optional[Mapping[str, Sequence[str]]] = None,
           passes: Sequence["PassStep"] = (),
           extra: Sequence[str] = ()) -> str:
    """The bench-facing summary, in markdown: the order of operations and what not to skip.

    **It takes an ``EchoPolicy`` and a histogram, not an order.** ``fragment_counts`` is
    ``{fragments per reaction: how many reactions have that many}`` -- the only thing this
    ever wanted from a caller's constructs, and the only thing it now asks for.

    It used to take ``built``, ``placements`` and ``layout``. Two of those were entirely
    unused, left behind when the capping section moved out to its caller, and the third was
    read on exactly one line for exactly this histogram -- so a caller holding a plate rather
    than a campaign had to fabricate stand-in objects with a ``.construct.label`` and a
    ``.vector`` that nothing ever looked at. A signature asking for objects it does not use
    is how a package quietly acquires a dependency on somebody else's data model.

    Volumes and reagents are rendered from the policy that dosed the plate, which is in the
    worksheet's lock -- a rendering of a recorded number, not a second copy of one. Deferring
    them to "the ECHO worksheet and the lab protocol" left them in neither: the worksheet is
    a five-column picklist with nowhere to put a reagent or an incubation. The INCUBATION is
    the one of those that does not come from the policy, because it is not a property of the
    constants: it is per construct, so it comes from this plate's fragment counts through
    ``_incubation_section``.

    **It stops at the incubation, plus the capping route.** This is not the sheet the
    cloning is run from -- the picklist is what the instrument eats and ``<order>_wells.md``
    is what the bench reads at the plate -- so it carries what a person has to KNOW (what is
    missing, what the reaction is, what to make, how long to leave it) and not a second copy
    of what the picklist already says. Capping survives the cut because it is not on the
    ECHO at all: it is a manual digest whose one instruction, done wrong, destroys a tube
    that was paid for, and nothing else this run writes says it.

    Written from the same ``built``/``placements`` as every other artifact, so it cannot
    disagree with the plate map about which well is which. ``recipes`` arrives for the same
    reason and one step further on: the summary page draws the master mix beside the plate
    maps, so the two renderings are handed one ``echo.recipe_rows`` list rather than each
    deriving its own.
    """
    lines = [f"# Cloning instructions — {base}", "",
             "One reaction per construct. **Never pool two constructs**: overhangs are "
             "properties of the junction, not the design, so pooling designs cut at the "
             "same boundaries yields chimeras nobody asked for.", ""]
    lines += _undelivered_section(undelivered)
    # BEFORE the reaction sections, because it is the shape of the run: a person reading
    # this at the instrument needs to know there are two runs before they read what one
    # run does. `plates.passes` derives it, so this and the per-pass picklist files cannot
    # disagree about which plate goes on first.
    lines += _passes_section(passes)

    sizes = {int(k): int(v) for k, v in dict(fragment_counts).items() if v}
    # The reagent wells are NOT enumerated here. `_mix_recipe_section` gives one row per
    # well a few lines down, and a second listing is the same table twice -- the failure
    # this file is otherwise careful about, one fact rendered from two places. What is
    # worth saying once is that the mix is per BACKBONE: a construct assembled against the
    # wrong one is a dead reaction -- fragments cut for a TATG/TAAT backbone cannot ligate
    # into an AGGA/TTCC one -- or a right-sized protein with its tag on the wrong terminus,
    # where two backbones share their ends and differ only in where they put it. The second
    # is the one nothing else can see.
    lines.append("## Reactions on this plate")
    lines.append("")
    lines.append(", ".join(f"**{sizes[size]}** x {size}-fragment"
                           for size in sorted(sizes))
                 + " — one reaction each, drawing the master mix for its own backbone.")
    lines.append("")
    # The enzymes this PLATE uses, off the mix plan -- which got them from the vector table.
    enzymes = sorted({w.enzyme for w in plan.wells if w.enzyme})
    if not enzymes:
        # Not a default. A plate with no mix well has no reactions, and a chemistry section
        # naming an enzyme nothing on the plate is cut with is the defect this change is
        # about, reached from the other side.
        raise ValueError(
            "no mix well on this plate carries an assembly enzyme, so there is no reaction "
            "chemistry to describe. This is a bug in `echo.mix_plan`, not a bad plate.")
    if plan.reaction_ul_by_label:
        lines += _resolved_chemistry_section(policy, plan, enzymes)
    else:
        lines += _chemistry_section(policy, enzymes, mix_nl)
    # THE MIX RECIPE COMES BEFORE THE INCUBATION, because the document now ENDS at the
    # incubation and the recipe is what a person acts on. It used to sit after it, which
    # was harmless only while three more sections followed.
    lines += _mix_recipe_section(policy, recipes)
    # From `sizes`, the plate's own fragment histogram, and not from the policy: the SOP's
    # incubation is per construct and a plate carries several fragment counts at once.
    lines += _incubation_section(sizes)

    # **This is where the document stops, and what it deliberately no longer carries.**
    # It is not the sheet anybody runs the cloning from -- the picklist is what the
    # instrument eats and `<order>_wells.md` is what the bench reads at the plate -- so a
    # per-construct reaction table here was a second copy of the destination map, and the
    # deduplicated-well and padded-fragment listings were commentary on the order rather
    # than steps. Removed 2026-08-27 at the bench's request. Restating them would be the
    # failure this package is otherwise careful about: one fact rendered from two places,
    # which drift.
    #
    # The capping section stays, and it is the exception ON PURPOSE. It is not part of the
    # ECHO run at all: it is a manual digest, and its "digest THAT ONE eBlock alone" is the
    # one instruction whose violation destroys an eBlock that was paid for. Nothing else
    # written by this run says it. `relayout._refuse_lost_capping` refuses a rebuild that
    # loses it, which only means anything while it is still rendered here.
    lines += list(extra)

    return "\n".join(lines).rstrip() + "\n"
