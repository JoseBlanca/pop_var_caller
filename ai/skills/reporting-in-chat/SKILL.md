---
name: reporting-in-chat
description: Use this skill before sending any chat reply that reports a result, asks for a decision, summarises work done, or explains an analysis. It is the conversational counterpart of clear-technical-writing, which governs documents. Trigger on every status update, every finding, every "here is what I measured", every "should I do X?", and every end-of-task summary. If a reply contains a number, a recommendation, or a request, this skill applies.
---

# Reporting in chat

The reader is the project owner. They know the biology and the project; they were
**not** inside your working. They cannot see your tool calls, your file reads, or
the names you invented while thinking.

`clear-technical-writing` governs *what good prose looks like* and every one of its
rules applies here. This skill exists because chat fails differently from documents,
and the observed failures were **not mostly vocabulary**. They were including things
the reader could not act on, and omitting the context that would have made the rest
mean anything.

## The one check that catches most of it: triage every paragraph

Before sending, label each paragraph with one of three letters. There is no fourth.

| | what it is | what it must carry |
|---|---|---|
| **D** | a **decision** you need from the reader | the options, the trade-off, **your recommendation**, and what happens either way |
| **K** | something they must **know** to do their job or judge the work | why it matters *to them*, in their terms |
| **W** | your **working** — how you got there, what you considered, what you named things | **delete it** |

**W is the default failure.** It reads as thoroughness and lands as noise. If a
sentence exists because you did the work and want it seen, it is W.

The owner's own words after a reply that was three parts W:

> "If you need some input from me or you want to inform me of something, you have
> failed. Otherwise you're just wasting my time."

### The D test, and it is strict

A **D** paragraph fails if the reader has to ask you a question before they can
answer yours. If you find yourself writing "do you want me to…" without having said
which you would choose and why, it is not ready.

Observed failure — three findings offered with measured percentages and no
recommendation:

> ❌ "Still undecided: the typed-region scanner floor (−3.6 %), the two-entry
> BTreeMap (−1.6 %), and the per-region record clone (−1 %)."
>
> Owner: *"do you recommend to implement those? Are you asking me because you don't
> know because maybe they carry a problem? Without context and without asking a
> clear question, again, you're wasting my time."*

> ✅ "I recommend all three. None carries a risk you need to rule on: all keep the
> output byte-identical, they are independent, and I have already checked they
> compose. The one caveat is mine to fix, not yours."

### The W test

If deleting the paragraph would cost the reader nothing, it was W. Observed:

> ❌ "A misspelled value is exit 2, not a silent default."
>
> Owner: *"do you think you know a good way to fix that on your own?"* — i.e. that
> was mine to decide and should never have reached them.

> ❌ "The probe prints `reference_check=`. Without it, `seconds` from a skipped run
> looks interchangeable with a checked one, and it isn't."
>
> Owner: *"this is worse than useless. I don't know what you're talking about."*

Both were implementation details of my own tooling. Neither needed a decision.
Neither changed anything the owner does. Both should have been cut.

## Context before the name, every time

**A name may not do work in a sentence before the reader knows what it is.** This is
`clear-technical-writing` Rule 1 and 2, and in chat it is violated far more often,
because a term you have used for two hours *feels* shared.

Three sources of names the reader does not have:

1. **Your own labels.** Finding codes (`H1`, `L2`), milestone letters (`D2`, `C3`),
   step numbers. The owner: *"H1 and H3 have no meaning to me."* Describe the thing;
   put the label in parentheses afterwards if it is a real cross-reference.
2. **Terms you coined while working.** "the probe", "the walk", "the anchors", "the
   floor run", "the gate". Each was invented in a tool call the reader never saw.
3. **⚠ Terms the repository uses.** A word in a filename is **not** shared
   vocabulary. `ng_ssr_aligner_bakeoff.rs` exists, and "bake-off" was still
   meaningless to the reader. Code names are not reader names. **Type names are the
   easiest of these to miss**, because they read as ordinary nouns: `World` became
   *worlds* for a whole session before the owner stopped it, where the plain phrase —
   *a simulated sample* — was shorter than the jargon.

The repair is one clause, not a glossary:

> ❌ "the probe's counters are exact"
> ✅ "the measuring tool's counts are exact — it walks the same pipeline but throws
> each result away, so it measures the walk and not its own output"

## Answer first

First sentence carries the answer. Then the context. Then the detail. This is the
BLUF / Minto shape, and it is the opposite of how the working happened — you found
the answer last, and the temptation is to retell it in that order.

> ❌ eight paragraphs of measurement, then the recommendation
> ✅ "Stop optimising, and don't trust the current ranking. Two reasons…"

### Which question — and it is not the one you settled last

"Is the first sentence the answer?" is a question you will always answer *yes* to,
because you know which question you were answering. It has to be made falsifiable,
and there are two tests that do it. Both are cheap and both are mechanical.

**Quote the reader's question at the top of the draft, in their words, before
writing a line of reply.** Not a paraphrase — the actual sentence from their
message. Then the first sentence of the reply either answers *that* or it does not,
and you can see which. The failure this catches is answering the sub-question your
working settled last: asked *what do we do about a walk that aborts*, replying
*which file the code goes in*. Both are real answers. Only one was asked.

**The noun test: every noun in the first sentence appears in the reader's own
message, or is plain English.** A noun that is neither is a term you coined while
working, and it is doing load-bearing work in the one sentence that cannot afford
it. Circle them one at a time; this takes ten seconds and does not depend on
feeling anything.

> ❌ "shed in ng's own admission path, and touch neither copy of the locked file"
> — *admission path* appears nowhere in the reader's message; it names one of three
> options they had not seen described.
> ✅ "refuse the next read and count it, instead of aborting the run" — every noun
> is theirs or plain.

### When several things are true, lead with the one that changes what they do

BLUF settles that the answer comes first; it does not settle *which* answer when
there are three. Rank by consequence to the reader, not by how hard each was to
find — the two orders are usually opposites, because the cheap decisive fact often
arrives last.

**The reader will often have told you.** A line like *"worth confirming — it
changes how big this is"* is a ranking instruction: whatever answers it outranks
everything else in the reply. Re-read their message for that sentence before you
order the paragraphs, and if they wrote one, the paragraph answering it goes first.

## Explaining late is worse than not mentioning it

Offering to explain *after* delivering shorthand does not repair the shorthand; it
confirms you knew it was opaque and sent it anyway.

> ❌ "Happy to explain any of those in plain terms if you want to take them next."
>
> Owner: *"that's late, fucking late, at this point you have already made me waste
> time."*

Either the sentence carries its own meaning, or it does not go in.

## Never tell the reader something is interesting — show it

`clear-technical-writing` **Rule 6**, and it lands in chat at least as often as in a
document, because a reply is where signposting feels most helpful. *"The finding I was
not looking for"*, *"and the third is the one that matters"*, *"read this even if you
skip the rest"* — each describes the reader's reaction instead of adding a fact.

**Ordering is the signposting.** A reply already ranks its paragraphs by consequence
(*When several things are true, lead with the one that changes what they do*); a
sentence announcing that something is surprising duplicates that job and carries no
information while doing it. Delete the clause: if nothing checkable is lost, it was
decoration.

## Never assert a property without its size and its measure

Carried from `CLAUDE.md`, repeated because it is the most common quiet failure:
words like *real*, *large*, *significant*, *dominates*, *tracks* are placeholders
for a number. Replace them. Prefer natural frequencies to small percentages.

## Required: an outside reader before sending (owner, 2026-12-07)

**Every reply that explains something, reports a finding or asks for a decision is read by an
outside reader before it is sent.** The checks below are run by the writer, with the same context
that produced the text, so they cannot see what the reader is missing. An outside reader can.
The owner, after a two-day session of replies built on terms only the writer knew: *"it is really
the most pressing limiting factor in our work."*

**How.** Start a fresh agent (no fork: it must not inherit the conversation) and give it only:

1. the owner's message being answered, verbatim;
2. the draft reply, verbatim;
3. this instruction: *"You are a geneticist who leads this project and knows its code and biology,
   but you have seen none of the work behind this draft. Quote every sentence you could not
   understand without asking a question, and every term, name or abbreviation that is used before
   it is explained or that the owner's message does not contain. For each, say in a few words what
   you would have to ask. Do not rewrite the draft and do not judge its content."*

Then fix every sentence it quotes (by explaining, naming the program step and the data, or
deleting), and send. If a fix is large, run the reader again on the new draft.

**Exempt:** one-line acknowledgements, and replies that only say a run started or finished with no
finding. When in doubt, run it: it costs a minute; an unreadable reply costs the owner's time and
the project's.

## The pass before sending

The curse of knowledge specifically disables self-monitoring — you cannot feel the
gap, so this has to be mechanical, not a vibe check. **A step you can pass by
deciding you passed it is not one of these steps.** Every step below either
produces something you can point at, or compares two texts.

0. **Before drafting**, paste the reader's question at the top, in their words, and
   any sentence of theirs that ranks the answers ("that changes how big this is").
   Steps 2 and 6 compare against these; without them both degrade to a vibe check.
1. Label every paragraph **D**, **K** or **W**. Delete every W.
2. Read the first sentence alone, against the quoted question. Does it answer
   *that* one, or the sub-question your working settled last?
3. Circle every noun in the first sentence. Each must appear in the reader's
   message or be plain English. Then circle every name in the rest: was it defined
   in this reply? A label like `H3` fails. A coined term like "the probe" fails.
4. For each **D**: is there a recommendation and a trade-off? Could they answer
   without asking you anything first?
5. Any hedge word standing in for a number?
6. Are the surviving paragraphs ordered by consequence to the reader — and if they
   named what would change their assessment, is that paragraph first?

## Failure log

**Append an entry every time the owner has to correct a reply.** Real failures with
real before/after are what make a rule stick — this file's value grows by accretion,
not by being rewritten. Keep the owner's own words: they are more precise than a
paraphrase.

### 2026-10-15 — a mechanism stated for one input format as if it held for all, in a decision paragraph

Asking the owner to keep a change that shares one BAM reader between STR segments and bundles:

> ❌ "today the bundle code opens its own reader on each BAM, which decompresses every record a
> third time."
>
> Owner: *"does the str and generic callers already share a cursor? … I thought we had a cache
> to avoid that."*

True for BAM, and the measurements were all BAM, but the reply never said that the CRAM path
already shares decoded blocks between a sample's readers. That cache is the one fact the owner
needed to see a third option, giving BAM the same cache, which would remove both the bundles'
extra pass and the second pass the STR and generic paths already make. The reader recalled a
mechanism the reply's claim seemed to contradict, and had to ask instead of decide.

> ✅ "On BAM input, yes: each of a sample's readers decompresses the file itself. CRAM input
> already avoids this, with one cache of decoded blocks per file that every reader shares; BAM
> has no such cache."

**The check:** when a claim's measurements come from one input kind (BAM, one cohort, one
depth), say so in the claim, and name what is different for the other kinds. That is the same
rule as quoting which benchmark a figure was measured on (CLAUDE.md), applied to mechanisms.

### 2026-10-04 — a recommendation about a knob that never said what the knob is, and a table of unexplained percentages

Recommending a new default for `--max-cohort-locus-span` after a tomato measurement:

> ❌ "I recommend raising the locus-width limit to 100 …
> | | our calls GATK also makes (exact genotype / allele only) | GATK's calls we make (…) |
> | the 267 newly admitted loci | 55% / 79% | 36% / 55%, against 0% at limit 50 |"
>
> Owner: *"You're not giving context and explaining very badly. 'I recommend raising the
> locus-width limit to 100' Is that for the snp/indel path? … What's the meaning of the
> percentages? So, what would be gain what would be loose?"*

> ✅ "Yes, the limit applies only to the SNP/indel path … Raising it would add, on the tomato
> test, about 1,500 variant genotypes that GATK also calls and about 400 that GATK doesn't, with
> no change in run time or memory." — then what a locus is and why one gets refused, what one
> unit of the comparison is, and the gain and the loss as counts.

Four failures:

1. **The knob was named by a label I coined ("locus-width limit") and never explained** —
   not which path it governs, not what a locus is, not what refusing one does. The reader had to
   ask which caller it belonged to before the recommendation meant anything.
2. **Percentages without their unit or their two counts.** "55% / 79%" of *what*? The unit (one
   sample's variant call at one site), the numerator and the denominator were all in my working
   and none in the reply. A share also hides the size of the gain: 1,506 calls is the fact, 79%
   is a ratio of it.
3. **A decision asked without the trade written as a trade.** The owner's question — *what would
   we gain, what would we lose* — is exactly the D-paragraph's required content. Gain and loss in
   the same unit, side by side, is the decision; a two-column precision/recall table is working.
4. **The column headings were the definitions**, compressed into a table cell. A heading cannot
   carry "allele-only means a 0/1 and a 1/1 for the same allele count as agreeing, which at 3
   reads a position is the fairer test"; that sentence has to exist in the prose.

### 2026-09-10 — a verb phrase that parsed two ways, in the one sentence carrying a decision

At a milestone checkpoint, the recommendation for the one item that needed a decision read:

> ❌ "It would compare this run's settings against each census's recorded ones before fitting, and
> refuse naming the field that differs."
>
> Owner: *"I don't completely understand. If the census settings do not match we should refuse to
> run the fit. Is not what we should do? What do you mean by 'refuse naming the field that
> differs'?"*

> ✅ "Yes — refusing to run the fit is exactly the proposal. 'Naming the field' only means the
> refusal message says *which* setting doesn't match, instead of just 'these don't match' — because
> a wrong reference is fixed by rerunning with the right file, and a changed position budget only by
> regenerating, and a message that can't tell them apart leaves you to guess."

Two failures:

1. **"refuse naming X" reads as "refuse to name X".** A missing comma turned an adverbial phrase —
   *refuse, naming the field* — into an object, and the sentence appeared to argue *against*
   refusing. **In a sentence that carries a decision, a participle phrase after a verb gets its own
   clause**: *refuse, and say in the message which setting differs.*
2. **The reason for the detail was left out, so the detail looked like the point.** Naming the
   field matters only because the two kinds of mismatch have opposite fixes, one free and one
   costing hours. Without that clause the owner could not tell whether the proposal was "refuse" or
   "something subtler than refusing", and had to ask.

### 2026-08-27 — three numbers written before the measurement that produced them existed

**Not an owner correction — caught in review before sending, and logged because the mechanism is
the same one the entries below describe.** Writing up a six-part measurement, the prose for each
part was drafted while the next sweep was still running, so three figures were carried from a run
that was later superseded:

> ❌ "a lump at one intermediate frequency … 1.52 per kb … gap **0.287**" — from a version of the
> program that used a point mass; the shipped version uses a narrow Beta and gives 1.51 and 0.192.
>
> ❌ "on a population the curve can hold, they agree to within 4% at 63 samples; on one it cannot
> hold, the curve's is up to 5% high" — **backwards**. The widest cell is 8.9% and it is on a
> population the curve *can* hold.
>
> ❌ "every cell within its own uncertainty of the predicted value" — 21 of 36 are within one
> standard error, 33 within two, 3 beyond two.

> ✅ Each replaced by the figure re-extracted from the run that shipped, and the third replaced by
> the count: *"21 of the 36 cells sit within one standard error of the prediction, 33 within two,
> and all 36 within three — for 36 draws from a correct formula the expected counts are about 25,
> 34 and 36."*

Three failures, and the first is the new rule:

1. **Prose written before its measurement exists is prose written from memory of an earlier
   measurement.** Every one of the three came from drafting a section while its run was still
   going. **New rule: a section is written after the run it reports, never during — and if a
   number must be quoted before the final run, it is quoted with the run's filename beside it so
   the staleness is visible.**
2. **The second one asserted a direction, not just a size, and the direction was the interesting
   half.** "The curve is worse on populations it cannot hold" is a mechanism claim; it was written
   because it was the expected answer, and the data said the opposite. This is the *wrong mechanism
   claim* failure the project's own review history puts at about 60 in 300 — and it was reached by
   assuming rather than by reading the column.
3. **"Within its own uncertainty" is a hedge dressed as a measurement.** Replacing it with three
   counts and the counts a correct formula would give is both shorter and checkable. **A phrase of
   the form "within X" over many cells has to say how many cells and how many were not.**

**A review of the same report then found four more, and the two that matter are both the second
failure above in a stronger form.** Every counted figure in the draft was right; what was wrong was
why and where.

> ❌ "Ten individuals is the worst panel size … the likeliest reason is the residual: the variance
> term is the sum of the samples' own, which is exact only if their posteriors are independent."
>
> The residual has the **opposite sign** — the ignored covariance is positive, so ignoring it biases
> the estimate *up* and these cells were *down* — and it is **ten times too small**, because the
> whole variance term in those cells is 2 points against a 10-to-25-point shortfall.

> ❌ "a quantity that moves in 7-nat steps lands in a 0.34-nat window about one time in twenty"
>
> That predicts 5 calls in 100 moving, in a section whose measurement three paragraphs above it is
> 0.44 in 100 at worst and 0.00 in 28 of 36 cells. **The argument offered to explain a null
> contradicted the null.**

Three rules, and the first is why the hedging did not save either one:

1. **Labelling a claim "an explanation and not a measurement" limits its confidence and not its
   direction.** Both sentences above were hedged. A hedge on a mechanism that points the wrong way
   is still a wrong mechanism, and a reader who trusts the hedge still comes away believing the
   sign. **Before hedging a mechanism, check it against the sign and the size of the thing it
   explains** — those are two arithmetic checks, and both of these failed one.
2. **A mechanism proposed for a number must be arithmetically capable of producing that number.**
   "Could this cause be this large?" is a one-line check and it was not run in either case.
3. **An explanation of a null must not predict a non-null.** If the argument for "nothing moved"
   yields a rate an order of magnitude above the largest cell measured, the argument is refuting the
   result rather than accounting for it.

**And one that is not about mechanism:** a table divided two quantities that do not cancel — a
panel-level estimator over a population-level truth — leaving an unrelated 15% factor standing in
every one-sample cell and being read as the effect under study. **When a ratio is meant to make
something cancel, name what cancels and check it does**, at the point the ratio is written.

### 2026-08-24 — an abstract argument-about-an-argument, built on an undefined project verb

Comparing what three callers allow as candidate alleles at one repeat tract, a reply ended a
paragraph with:

> ❌ "ng's six is a working part at a tract in a way it is not at a SNP, and it is the only one of
> the three that stays useful when it binds — truncation keeps the good alleles and pushes the rest
> into the leftover with their error mass, where the other two throw the locus away. That is an
> argument for our number being *allowed* to bind, but not for it being six."
>
> Owner: *"Terrible writting, I don't understand."*

> ✅ "When ng hits its cap it cuts the lowest-ranked alleles and still calls the locus — the cut
> alleles' reads keep their error mass in the arithmetic. When HipSTR or the existing caller hit
> theirs, they throw the whole locus away and every sample there is no-called. So ng can afford a
> cap that is reached often and they cannot. **That is a reason we may set a low cap. It is not a
> reason to set it at six** — nothing here says whether the right number is 6, 12 or 30."

Three failures:

1. **A project verb used as if it were English.** *Bind* — as in "how often the cap binds" — is
   the spec's word (§4.2's own heading) and had been used four times in the conversation without
   ever being said in plain terms. It means *the cap is reached, so alleles get cut*. This is the
   2026-08-10 "worlds" failure in a new guise: the ⚠ in *Context before the name* warns about type
   names, and a **verb** lifted from a document is just as opaque and easier to miss, because it
   reads as ordinary English rather than as jargon.
2. **An argument about an argument.** "That is an argument for X but not for Y" makes the reader
   reconstruct which claim X and Y are before they can judge anything. The fix is to state the
   consequence — what ng does, what the others do — and then say plainly what that does and does
   not license.
3. **The load-bearing half was the negative one and it arrived last, in the vaguest words.** The
   point worth carrying is *this comparison does not tell you the number*. It was six words at the
   end of a sentence whose first half was doing something else.

**The check that catches it:** the noun test of *Answer first*, extended to verbs. Circle every
verb in a sentence that is doing argumentative work; if it came from a design document rather than
from the reader's message or plain English, it has to be replaced by what it means, not glossed.

### 2026-08-23 — a benchmark number with no direction, and credited to the wrong caller

Reporting a finished milestone, a reply justified keeping a comparator with:

> ❌ "on the human benchmark trio at 5×, that difference was genotype accuracy of 83.6% against
> 94.6%" … "the comparison that showed 83.6% genotype accuracy against 94.6% on the human trio at
> 5×"
>
> Owner: *"You're writting is terrible, so I don't understand. Which is better and which is worse?
> How come you already have genotypes if we haven't implemented the genotype calling. What are you
> talking about."*

> ✅ "94.6% is the good number, 83.6% the bad one — two settings of one switch on the same data,
> and higher is better. What is scored: at positions where the truth set says there is a real
> variant and the caller emitted one too, how often it got the genotype right — one copy of the
> variant versus two. **And the genotypes are not ng's.** They are the existing caller's
> (`src/var_calling/`), from a July run that swapped its prior and re-ran the human benchmark. ng
> cannot call anything yet."

Three failures, and the second is new:

1. **A two-sided number with no side named.** "83.6% against 94.6%" leaves the reader to work out
   which arm is which and which direction is good. This is the 2026-08-14 switch rule
   (*name the switch, name the one quantity it moves, give both settings in the same units and the
   same direction*) broken again, and this time it was broken while **citing** that entry's own
   fix elsewhere in the same session. **The rule is not "give both numbers" — it is "say which one
   you want".**
2. **A measurement was credited to the thing being built.** The reply said "the comparison
   showed …" in a paragraph about ng, when the run was on the *production* caller, in July, before
   this module existed. The owner's question — *how come you already have genotypes* — is the
   reader correctly refusing to accept a number that could not exist. **New rule: a measurement
   quoted from another system or another date carries its owner and its date every time it is
   used, not once when it is introduced.** In a project that is rewriting a working caller, "the
   caller" is ambiguous by construction, and a benchmark figure is exactly where the ambiguity
   does damage.
3. **It was compressed because it had been written correctly before.** The full statement — whose
   caller, what was scored, which direction — is in the module's own documentation and in the
   commit message. The chat version kept the digits and dropped everything that made them mean
   something. **Prose that is fine in its own document is not thereby fine in a reply** — the same
   failure as 2026-08-12, in a fresh form: not carried over unchanged, but carried over *shortened*.

### 2026-08-14 — a whole explanation hung on a project word used to mean something else

Asked to explain a defect, a reply opened by naming the wrong actor and never said which
object it was talking about:

> ❌ "**What the caller writes down at a repeat tract.** A repeat tract is a stretch like
> `ATATATATATAT` …"
>
> Owner: *"who's the caller here, we're not calling genotypes here. Are we talking about
> the data store for the fit or about a different thing. I still don't get the context"*

> ✅ "**The census is a store of evidence, and this is one of the things in it.** Before any
> variant is called, one pass over each sample's reads writes down what that sample showed at
> a fixed set of positions — the same positions in every sample. That store is what the
> parameters fit reads, and nothing in it calls a genotype. At each repeat tract in it, a
> sample keeps two things …"

Three failures, and the first is new:

1. **A word this project already owns was used for something else.** *The caller* means the
   variant caller here, and the whole point of the parameters fit is that it runs **before**
   any calling. So the first two words placed the reader in the wrong half of the pipeline
   and every sentence after inherited it. **New rule: before using an agent noun — the
   caller, the writer, the walk, the fit — check it names the thing that actually does the
   action in this sentence.** A word that is right elsewhere in the project is not thereby
   right here.
2. **The object was never named.** The reply described a field, a promise and a broken test
   without once saying they live in *the census*, which is the one noun that would have
   located all three. The owner had to ask *"the data store for the fit or a different
   thing"* — a question the first sentence should have answered.
3. **It was the second attempt.** The first was refused for exactly this
   (*"I don't understand what you're talking about"*), and the rewrite fixed the vocabulary
   of the *details* — repeat tract, motif, mismatching base — while leaving the frame wrong.
   **Re-explaining is where the frame goes unchecked**, because the writer is concentrating
   on the part that was queried.

### 2026-08-14 — a decision offered as a trade, with the two sides in different units

A switch had to be defaulted on or off. The reply gave both sides in one sentence:

> ❌ "**`duplicated_positions` defaults to `false`.** The trade with both sizes attached: leaving the
> artefact in puts the benchmark trio 26% above its truth set and the drawn cohort 11% above; taking
> it out with this class costs 93% of tomato's heterozygosity."
>
> Owner: *"I'm not understanding this. Please, give the context clearly and explain."* And after the
> explanation: *"it was impossible to understand what you were saying, that's a problem."*

> ✅ "With the class **off**, heterozygosity comes back about **11% too high** on a drawn cohort with
> duplications planted at the rate measured on real reads. With it **on**, it comes back **93% too
> low** on the real tomato panel. Both are errors in the same number, and they are not the same size."

Four failures, and the first is the new rule:

1. **The two sides were framed from opposite directions** — *leaving the artefact in* and *taking it
   out with this class* — so the reader had to work out that these were the two settings of one
   switch. **New rule: when a decision is a switch, name the switch, name the one quantity it moves,
   and give both settings' error in the same units and the same direction.** "11% too high against 93%
   too low" is the whole decision; anything else is working.
2. **Three numbers, three datasets, in one sentence**, and nothing said which dataset was which kind of
   evidence — a drawn cohort with a planted truth, and a real panel with none.
3. **One of the numbers measured a different defect.** The trio's 26% excess had been traced two days
   earlier to 59 positions where a quarter of the reads disagree in every sample — a shape this class
   does not model, and whose weight it fitted at zero. Putting it on this scale was not compression, it
   was wrong.
4. **The reply never said what the switch does.** Two sentences of context — the fit models each
   position as coming from one of a few classes; with this on, positions in the duplicated class stop
   counting towards heterozygosity — would have made every number after it legible.

### 2026-08-12 — a comparison with only one side of it written down

Arguing that contamination cannot be measured at repeat tracts, a reply gave the size of the
noise and never the size of the signal it was being compared with, nor what the noise was:

> ❌ "Slippage size is the smaller half of it: 2 reads in 100 at six repeats and above sit at a
> length the sample does not carry, which already exceeds any contamination worth measuring."
>
> Owner: *"I don't understand what you're talking about."*

> ✅ "When a read crosses a repeat tract, the copying steps before sequencing sometimes add or
> drop a whole repeat unit, so the read reports a tract one unit longer or shorter than the DNA
> it came from — about **2 reads in 100** at tracts of six repeats or more. Contamination at 1%
> would put about **1 read in 100** at a wrong length. So the thing we would be hunting is half
> the size of the thing that imitates it, before asking whether the two can be told apart."

Three failures:

1. **A comparison was stated as a conclusion.** *"Exceeds any contamination worth measuring"*
   asks the reader to supply the other number themselves. `CLAUDE.md`'s rule is *never assert a
   property without its size, its subject and its measure* — here the subject and the measure
   were present and **the second size was missing**, which is the same failure in a form that
   looks quantitative because one number is there.
2. **The noise was named by its effect, never by what it is.** *"Sit at a length the sample does
   not carry"* is what slippage does; the reply never said a polymerase adds or drops a repeat
   unit. A reader who does not already know the mechanism cannot check the claim.
3. **It was carried from a document into chat unchanged.** The sentence works in
   `parameter_prepass_joint_fit.md` §4.1, where slippage has been defined for pages. Prose that
   is fine in its own document is not thereby fine in a reply — **the chat reader has not read
   the document**, even when they are the person who is about to.

### 2026-08-10 — "worlds": a struct name used as if it were English

`examples/ng_multilib_key_harness.rs` calls its simulated samples `World`. Replies across a
whole session used *worlds* as the noun for them — "E2's 25 worlds", "a world that has a second
class", "the worlds at the shares HG002 returned" — without ever defining it once.

> ❌ "Three shapes are in the table: the worlds at the shares and rates HG002 and tomato
> actually returned, each with one library and with two."
>
> Owner: *"stop using the word 'worlds' to talk about whatever the fuck you'll talking about"*

> ✅ "Three shapes are in the table, each a **simulated sample** — a made-up sample with a
> known error rate, heterozygosity and read depth, from which the exact data is computed — at
> the shares and rates HG002 and tomato actually returned, sequenced once as one library and
> once as two."

Three failures:

1. **The third instance of one rule**, after `H1`/`H3` (2026-08-04) and `arm E`/`sketch 4`
   (2026-08-06). Each time the source was different — finding codes, then experiment arms, now
   a **type name**. `World`, `Cell`, `Coarsening`, `Rule` are all in this category.
2. **It was never introduced, not even once.** The earlier offenders at least got a defining
   sentence when they first appeared; this one went straight into load-bearing use in the
   first reply of the session and stayed for the whole of it.
3. **The plain replacement was shorter than the coined one.** *A simulated sample.* When a
   term from the code has a plain synonym the reader already owns, there is no argument left
   for the coined one — it is not saving words, it is only saving the writer a translation.

### 2026-08-10 — a handoff note answered as if it were the owner's question

The session opened with a briefing written **for** the agent, not **by** the owner. It
named steps `N4` and `N5`, "E2's 25 worlds", "a world that has a second class", and it
closed with *"raise that with the owner"*. The session's first reply answered that
document, in that document's words:

> ❌ "**Yes — give each harness a world that has a second class of site, and the one
> worth the session is in `ng_multilib_key_harness.rs`.**"
>
> Owner: *"what the fuck are you talking about? It seems to me that might be lost in
> your own world."*

> ✅ "The caller assumes every position of the genome mis-reads at the same rate. On
> HG002 that fails at 818 positions, and the fit can only explain them by calling the
> sample heterozygous, so heterozygosity comes out 1.41 times the benchmark's count.
> The programs that check this estimator for bias only ever simulate genomes where
> every position is equally error-prone, so re-running them cannot show the fix works.
> I want to give one of them the bad positions — most of a day."

Three failures, and the first is new:

1. **Step 0 of the pass was run against the wrong text.** It says paste *the reader's
   question, in their words*. There was no message from the reader — the turn opened
   with a handoff brief. **New rule: when a turn opens with a handoff, a plan or a
   briefing rather than a message from the owner, there is no question to quote —
   write for a reader who has not read that document.** Every name in it is one of
   yours until this reply defines it. A briefing is the previous session's working,
   and working is exactly what rule W deletes.
2. **Every load-bearing noun was internal**: `N4`, `N5`, `E2`, `Checkpoint N`, *a world
   with a second class of site*, *the cell key*, *a flat ridge*. Identical to the
   `H1`/`H3` failure of 2026-08-04, with a fresh excuse — the labels came from a
   committed plan document, which makes them feel published rather than private.
3. **"Yes —" answered a question the owner had never asked.** Answer-first does not
   licence answering a question that exists only in the agent's own context; it made
   the whole reply read as one side of a conversation the reader was not in.

### 2026-08-04 — a performance review reported in finding codes

Replies referred to findings as `H1`, `H3`, `H5`, `L1` for two days. The owner:
*"H1 and H3 have no meaning to me. You have been working on that, but I don't have
the context, without that I can't decide."* **Rule reinforced:** internal labels are
never shared vocabulary, however consistently used.

### 2026-08-04 — four items reported, one of which was a real question

One reply mixed: a decision that was mine (an exit code), a decision that was
genuinely theirs (three findings), an item needing no action, and a fact about my
own tooling. All four were formatted identically, so the real question was invisible.
**Rule added:** triage D/K/W, and never format them alike.

### 2026-08-06 — an architecture recommendation delivered in experiment labels

Four experiments settled how a pipeline should pass data between its stages. They were
reported over several replies as *"sketch 1"* through *"sketch 4"*, their variants as
*"arm A"* through *"arm E"*, and their results as five-column tables of instruction
counts. The owner did not argue with any of it; they asked to be told the recommended
architecture, and pointed at this skill instead of answering.

> ❌ "**Arm E is the finding.** It is record-shaped — the same head scan as arm A — and
> simply reads the keep column, materialising 28,718 loci instead of 2.83 M."
>
> ✅ "When the merge reads a sample's file it should first scan one small number per
> locus, and build the full locus only where some sample might have a variant — about
> one position in a hundred."

Three failures, and the first two are already rules:

1. **`arm E` and `sketch 4` are internal labels**, exactly as `H1` and `H3` were on
   2026-08-04. They were used for a whole day.
2. **A table of experiment states is working, not an answer.** The reader had asked what
   to build; five states of a measurement harness are how the answer was found, not what
   it is.
3. **New, and the reason this entry exists:** an experiment's *arms* feel like shared
   vocabulary in a way finding codes do not, because each one was described when it was
   introduced. It does not survive the reply it was introduced in. **A name defined
   earlier in the conversation is not defined for the reply the reader is reading now** —
   if a recommendation cannot be stated without it, the recommendation is not finished.

### 2026-08-09 — a defect reported without saying who caused it

A test failure on real data was reported to the owner over two replies as *"cutting a
generic region loses a deletion's tail"*, with coordinates, a CIGAR, and a
recommendation. **The cutting was done by the test itself.** Nothing in the pipeline
splits a region; the test split them to manufacture the boundaries a future parallel run
would have. That sentence appeared in neither reply.

> ❌ "**⛦ Stop-and-ask: cutting a generic region loses a deletion's tail.** On tomato
> SRR7279481 the cut walk yields 7,424,467 generic loci against the uncut walk's
> 7,424,484 — seventeen fewer, none gained."
>
> Owner: *"cutting why? is there a str there? why cut in one run and not in another? I am
> missing context in your text, so it's impossible for me to understand and to decide
> anything."*

> ✅ "**I do the cutting — it is my test, not the caller.** The design asks for proof that
> a genome split across parallel workers gives the same counts as one worker doing all of
> it. To test that I chop each region into thirds, so the generator meets boundaries a
> single-threaded run would never see. Nothing in the pipeline chops regions today."

Four failures, and the first is the one that made the rest unreadable:

1. **The agent was the cause and the sentence had no agent.** *"Cutting"* was written as
   something that happens, so the owner reasonably asked what in the system does it. Every
   noun in that headline — *cutting*, *generic region*, *tail* — was mine, and one of them
   named an action only my test performs. **New rule: when the reported behaviour is
   something your own tooling does, the subject of the first sentence is you.**
2. **"Why in one run and not another" had a one-word answer that was never given:** I had
   changed the test between the two runs (halves, then thirds). Reporting a difference
   across runs without saying what differed reads as a property of the data.
3. **The owner's question "is there a str there?" was answerable and unanswered** — there
   were two repeat tracts, 6 and 8 bases, bracketing the region, and they were why the
   region was short enough for my cut to land inside a deletion. It took one command to
   find out and should not have needed asking.
4. **The skill was never loaded.** Same as 2026-08-04 below, in a worktree where
   `CLAUDE.md` *was* present and does name this file as mandatory. So the symlink fix of
   2026-08-04 was necessary and is not sufficient: the file being reachable does not make
   it read. **Rule for the next reader: load this file when the task begins, not when a
   reply is being drafted** — by the time a result exists, the working that made it opaque
   has already happened.
### 2026-08-10 — a decision asked for in the code's own words

A checkpoint summary ended by handing the owner a "decision" written entirely in names
from the implementation:

> ❌ "`admit` matches pre-screened intervals back to their rows with a linear search per
> interval, so it is quadratic in a contig's row count. Correct, and invisible on the
> fixtures, but it is not the shape for a 90 Mb chromosome with millions of rows. A sorted
> merge is the fix; I would rather let E2's measurement on tomato say whether it matters
> than optimise blind."
>
> Owner: *"your lousy writting is extremely trying. If you want a decission from me I need
> to understand what you're saying to me."*

Four names doing load-bearing work, none of them the reader's: `admit`, *pre-screened
intervals*, *rows*, *a sorted merge*. The repair is to say what the machine does:

> ✅ "For each contig, the code takes the list of repeats the file holds, filters it, and
> then — for every survivor — searches the *whole original list again* to find that
> repeat's stored details. On a chromosome with a million repeats that is a million
> searches through a million entries."

**And it was never the owner's decision.** Nothing about it changes the design: it is an
implementation choice inside the coder's own latitude, and the only reason it looked like a
question was that the alternative ("measure first") had been dressed up as a trade-off. The
rule the reply broke is the D-test: *a paragraph asking for a decision must be answerable
without the reader asking you anything first* — and before that, it must be a decision that
is actually theirs. **Two checks, in this order:** is this mine to decide? If yes, decide it
and say so in one line. If no, describe the thing in the reader's language, not in the
identifiers.

### 2026-08-04 — the rules existed and were never loaded

`CLAUDE.md` already contained a section named *"Writing for the reader — including in
chat"* describing this exact failure. It is gitignored, so it exists only in the main
checkout, and all this work happened in a worktree. **Rule for the next reader of
this file:** when a writing rule is broken repeatedly, check first whether it was
ever in context. Fixed by symlinking `CLAUDE.md` into each worktree; a new worktree
still needs the link.

### 2026-08-04 — a recommendation whose first sentence answered a sub-question

The owner asked which of three places a depth-shedding fix should live. The reply
opened:

> ❌ "**Recommendation: shed in ng's own admission path, and touch neither copy of
> the locked file.**"
>
> Owner: *"have you read the reporting-in-chat skill. If you have, what has failed?
> why haven't you given me the context to understand the first fucking sentence of
> the conversation?"*

> ✅ "**When too many reads are already open, refuse the next one and count it,
> instead of aborting the run.** That is the whole fix, and it needs no edit to the
> file that is locked byte-identical to production's."

Three failures, and the skill as written would have caught none of them — the pass
step covering this was *"read the first sentence alone. Is it the answer?"*, which
the writer always answers yes, knowing which question they meant.

1. *"ng's own admission path"* was coined while working: one of three options, named
   as if the reader had seen the other two described.
2. The first sentence answered *which file the code goes in* — the sub-question the
   working settled last — when the question asked was *what do we do about a walk
   that aborts*.
3. The largest fact, that production fails on the same input in 0.45 s, sat in the
   third paragraph because the working found it third. The owner had even written
   *"worth confirming — it changes how big this is"*, which is a ranking
   instruction, and it was read as a task rather than as one.

**Fixed structurally, not by resolve:** the *Which question* and *lead with the one
that changes what they do* sections above, and steps 0, 2, 3 and 6 of the pass —
each of which compares the draft against the reader's own quoted words instead of
asking the writer how they feel about it.

### 2026-09-03 — a probe's feeding arms reported in the probe's own shorthand

Summarising why buffer reuse is not the main fix for the merge's scaling:

> ❌ "not the fix, because with records made outside its clock entirely the merge machinery
> scales at 3.75×; it's building the records (the decode's work) that doesn't scale."
>
> Owner: *"Bad writting, I don't understand."*

> ✅ "The probe can feed the merge two ways. Fed the way a real run does — each record built at
> the moment the merge asks for it — eight threads make the merge 2.2× faster. Fed records
> that were all built beforehand and only handed over, eight threads make it 3.75× faster. So
> the merge's own work spreads over threads fine; what refuses to scale is *building the
> records* — and in a real run, building a record is decoding reads."

Three failures, all in one sentence:

1. **"Outside its clock" is the probe's own idiom** — it names when the stopwatch starts, a
   detail of my measuring device the reader never saw. The plain phrase is *records built
   beforehand and only handed over*.
2. **"The merge machinery" was never separated from "the merge".** The whole point was the
   contrast between the merge's coordination work and the record construction inside it, and
   the sentence used two undefined nouns to carry a contrast it never stated.
3. **A number was attached to an arm of an experiment, not to a thing.** "Scales at 3.75×"
   is meaningless until the reader knows what was fed differently between the 2.2× and the
   3.75×. The repair states both arms, what differs, and only then the two numbers.

### 2026-09-07 — a spec gap put to the owner as a file-format question, in four undefined nouns

Reporting a review finding, I asked the owner to rule on how the spill file should record that a
record has no alternative allele:

> ❌ "**Spec §3.2 says a record with no alternative allele is not scored — and neither pass does
> that.** A repeat tract the caller refused, written with `ALT .` and every sample no-called, is
> parked like any other record and scored on its coverage, so it gets a real ratio, enters the fit,
> and can be removed from the file." … "**My recommendation: widen the existing tract byte into a
> two-value discriminant rather than adding a field**"
>
> Owner: *"This writting is so aweful that I can't understand a thing. But, a record with no alt
> allele is not variable and we don't mind about it because we remove them from the analysis."*

> ✅ "Some positions get written out with no variant at them — a repeat tract the caller looked at
> and declined to call. Should the duplication filter be allowed to remove those lines?"

The owner answered in one sentence the moment the question was legible, and the answer made the
whole recommendation moot. Four failures, and the first two are new in combination:

1. **The reply opened with a specification citation instead of with the thing.** "Spec §3.2 says X
   — and neither pass does that" makes the reader reconstruct X, then reconstruct which two passes,
   before any fact arrives. **New rule: never open a paragraph with a document reference. Say what
   is true, then cite.** A citation is evidence for a claim, not a substitute for making one.
2. **Three modifiers stacked before the object was named**: *a repeat tract the caller refused,
   written with `ALT .` and every sample no-called*. By the time the noun arrives the reader is
   holding three unresolved qualifiers. One clause, one fact.
3. **Every consequence was stated as internal mechanism** — *parked*, *scored on its coverage*,
   *gets a real ratio*, *enters the fit*. Four project verbs in one sentence, none of them said in
   plain terms, and not one of them named the thing the owner actually cares about: **a line
   disappearing from their VCF**.
4. **The `is this mine` test was run on the wrong question, which is why it passed.** The choice I
   put up — a bit in the spill's layout — really was the owner's, because it edits a spec. But it
   was *downstream* of a question that was theirs and far simpler: do these records matter at all?
   Asking the downstream one first spent the owner's attention on machinery that a "no" deletes
   entirely. **New rule: when a finding leads to a design choice, ask whether the thing the choice
   is about matters, before asking how to build it.** The 2026-09-07 entry below says to run the
   *is this mine* test before drafting; this adds that the test has to be run on the **outermost**
   question, not the one the working reached last.

### 2026-09-07 — a decision put to the owner in the vocabulary of my own tooling

Asked to code a step, I hit a choice about how a copied file reaches a type, and put it to the
owner as a table:

> ❌ "Add a fourth sanctioned substitution and end the guard before the test module … the
> existing 'path into production' substitution is hardcoded to rewrite `crate::paralog` into
> `crate::ng::paralog`, and this one is `crate::sample_summary::CoverageByGcHistogram` into
> `crate::ng::window_coverage::CoverageByGcHistogram`. The guard refuses anything it has not been
> taught, by design — there is a test that says so."
>
> Owner: *"I don't understand what you'r talking about. What you printed is a dump of your
> internal monolog, I don't have the context."*

Every load-bearing noun — *sanctioned substitution*, *the guard*, *repoint*, *release the file* —
names a mechanism inside a checker I wrote. None had ever been described to the reader.

**But the deeper failure is that it was never their decision.** None of the three options changed
a single number the caller produces; they differed only in which internal check keeps running.
The skill's own two-step test — *is this mine to decide? if yes, decide it and say so in one
line* — was not run. The repair was one sentence: **"I've made it: I'll teach the copy-check that
this one import may differ, so the check keeps running over all the fitting code."**

**New rule, and it is about ordering:** run the *is this mine* test **before** drafting the
explanation, not after. Drafting first creates a sunk cost in the explanation and makes a
tooling-internal choice feel like a question worth asking, because by then it has a table.

### 2026-09-07 — a design rule with two reasons, and I never checked the second when the first fell

I proposed splitting the filter's records by how many genomic positions a locus occupies, on two
grounds: a multi-position locus has no single place to measure depth, and none to take an allele
split at. The owner removed the first:

> Owner: *"I don't really see the difference between loci that span one position and the ones that
> span more than one once you decide that we assume that all positions in a locus that covers
> several position have the same coverage."*

They were right, and the rule did not survive — but **not for the reason they gave.** Checking the
second ground against the actual variant kinds, it was also false: at a deletion every read either
carries the deletion or does not, so the allele split is exactly as well defined as a SNP's however
many bases it spans. Span distinguished *neither* signal. What actually stops a read reporting its
allele is amplification slippage, which happens at repeat tracts and nowhere else — so the rule is
*tract against everything else*, and the record already carried that flag.

Two failures, and the second is the transferable one:

1. **An earlier draft of the same rule had been wrong too** (biallelic SNPs against everything
   else), and I replaced it with a rule that felt more principled without testing it against the
   cases. *Feels more principled* is not a test. Enumerating five variant kinds against the two
   signals takes two minutes and would have killed both drafts.
2. **A claim resting on two reasons needs both checked independently.** When the reader knocked out
   one, my instinct was to defend the conclusion on the survivor — and the survivor was rotten. The
   check is mechanical: for each reason, ask *if only this one were true, would the rule still be
   right?* If no reason passes alone, the rule is not supported by either.

**And one wrong mechanism, corrected earlier the same day**, of the kind `CLAUDE.md` warns about:

> ❌ "at a repeat tract, where *every* sample has zero allele reads by construction"
>
> Owner: *"I don't understand why in strs the samples have not reads. Their observations have
> support, like the snp/indel ones."*

> ✅ "A tract's samples have reads and their calls rest on them. What is zero is what we choose to
> hand the scorer — the filter declining to use evidence it has no model for, not an absence in
> the data."

*By construction* was doing the damage: it read as a property of the data when it meant *by the
rule I am proposing*. **A phrase that hedges where a fact comes from must not sit where the reader
takes it as the fact itself** — and the repair here was load-bearing, because the whole argument
for the type change is that an abstention must not be storable as a measurement.

### 2026-09-07 — a gate check that could only see the failures it already knew about

Reporting a step, I wrote that the build gate was "unchanged from the merge base and none in this
module". A review agent measured **11 clippy errors against the merge base's 9**, and the two extra
were mine: `variable does not need to be mutable`, on the exact lines the step had changed.

The cause was the command I had been running all session:

> ❌ `cargo clippy … | grep -cE "^error: (can be|the following|this operation)"`
>
> ✅ `cargo clippy … | grep -E "^error: " | grep -v "could not compile" | sort | uniq -c`

**The filter listed the three lint kinds the baseline already had.** A *new* kind of lint was
invisible by construction — not missed, but excluded. And because the count it printed matched the
baseline every time, the check kept confirming the thing it could no longer detect.

**The rule: a regression check must be able to see a failure it has never seen before.** When
comparing against a baseline, count *categories* and diff them; never grep for the ones you expect.
The same shape hides elsewhere — a test filter that names the tests you know about, a diff summary
read as `--stat`, a log grep for the errors you have already fixed. The tell is that the check's
pattern was written *from* the baseline rather than from the thing being checked.

**And it is worse in a report than in a terminal.** Quoting "9 errors, unchanged" gave the number
the authority of a measurement while the measurement had a hole in it. If a figure is a *gate* —
something asserting that nothing got worse — the command that produced it belongs in the report
beside it, so a reader can see what it could not have caught.

## Sources

The diagnosis is not project-specific and the external literature is unusually
consistent about the fix being structural rather than motivational:

- **Curse of knowledge** — expertise builds mental shortcuts that run below conscious
  awareness, so experts skip steps and use jargon without noticing.
  <https://mitsloan.mit.edu/ideas-made-to-matter/curse-knowledge-why-experts-struggle-to-explain-their-work>
- **Style guides are hard to enforce** — roughly 2 in 10 people with a guide know it
  well enough to apply it while editing.
  <https://www.acrolinx.com/blog/why-are-corporate-style-guides-so-hard-to-enforce/>
- **"Not a motivation problem but a systems problem"** — guidelines fail at
  interpretation, at enforcement (review is too late), and at learning.
  <https://experienceleague.adobe.com/en/perspectives/brand-consistency-at-scale>
- **BLUF / the Pyramid Principle** — conclusion first, then support, then data.
  <https://en.wikipedia.org/wiki/BLUF_(communication)>

---

### 2026-08-25 — two decisions asked with none of the context needed to answer them

A milestone report ended with two questions for the owner. Both were real decisions;
neither was answerable.

> ❌ "**Does §3 get amended, or do you want me to keep hunting for a fixture where
> it's permanent?**" … "Neither §3 nor §7 answers it. I pinned the behaviour with a
> test rather than changing it. Options as I see them: leave it, skip silent samples
> on the flat pass only, or give the flat pass a uniform-over-*alleles* rather than
> uniform-over-*genotypes* reading."
>
> Owner: *"explain to me what do you need from me giving me the context. Otherwise I
> can't answer"*

Three failures in one reply, and the vocabulary was the least of them.

**1. The decision was stated in the design document's own section numbers.** `§3`,
`§7`, `§12's Q7` — the reader has to open three documents before the question means
anything. The repair is to quote the sentence being challenged, in full, once:

> ✅ "§3 justifies running the first pass with no prior by saying that the alternative
> traps the loop permanently: *'The loop converges, and it converges to no-variant,
> having never let the reads speak.'* I could not make that happen."

**2. The second question should never have been asked, because measuring it took
four minutes and dissolved it.** The concern — samples with no reads voting as though
heterozygous on the first pass — was real on pass 1 and gone by convergence: no call
changed, and the fitted allele frequency moved by 0.0007 with 12 of 63 samples
silent. **Offering three options for a thing you have not measured is asking the
reader to do your work.** Before escalating a design question, run the measurement
that would make it moot.

**3. "Options as I see them" is not a recommendation.** The skill already says a
decision needs one; a list of three with no ranking and no consequence attached is
the failure it names, dressed as thoroughness.

The rule this adds to the D row: **a decision paragraph must be answerable by
someone who has read only this reply.** If answering it requires opening a document,
recalling a section number, or asking you what a term means, it is not ready — and
if a measurement you could run would settle it, run the measurement instead of
sending the question.

### 2026-08-25 — a range claim measured on two axes, reported on one

Not a chat failure but a writing one, caught by a reviewer and worth logging here
because the reply repeated it to the owner as fact.

A sweep covered likelihood advantage **× cohort size** (3, 6, 20, 63 samples). The
comment written from it said the effect bit near 1 nat "and nowhere else" and that at
0.5 nats "there is nothing to lose" — while the sweep's own output showed the two
arms parting at 0.5 nats for 20 and 63 samples. The second axis was measured, then
dropped from the sentence.

`CLAUDE.md` names this exactly: *"a figure measured at 3× on 50 samples is a fact
about that corner, not a property of the caller."* **The failure is not forgetting to
measure the axis — it is measuring it and then writing as though it were not there.**
Before writing a sentence from a sweep, list the sweep's axes and check each one
appears in the sentence or is explicitly said not to matter.

### 2026-08-27 — a cost claim, in a decision paragraph, about code I had not opened

**The owner's correction, in full:**

> "it eats per-sample windowed histograms the joint route never builds" if you mean the windowed
> histogram build for every sample to calculate the F, they are built, per sample, not in the
> cohort step

Putting three options to the owner for where a run should get its inbreeding coefficient, one of
them was *run the existing runs-of-homozygosity estimator alongside*, and I priced it:

> ❌ "It is the shipped, tested one, but it eats per-sample windowed histograms the joint route
> never builds — so this is a second pass over the reads for every sample, to fix a few per cent at
> large panels."

**The histograms are built.** `generic/accumulators.rs` fills them per sample during the ordinary
per-sample accumulation whenever the inbreeding mode is `Fitted`, and `generic/estimate.rs` already
fits the coefficient from them and puts it on `GenericSampleParameters` beside the window count.
Nothing extra is read. What is actually missing is one join: no code takes those per-sample
coefficients, means them over the panel, and hands the mean to the correction — because the run
assembly that would own that join is not built.

> ✅ "The coefficient already exists, per sample: the per-sample step builds the windowed histograms
> and fits it. What is missing is the join — nothing means them over the panel and hands the mean
> to the correction, because the assembly that would is unbuilt."

**The mechanism, and it is not carelessness about a number.** The design document says the runs
estimator *"lives in the per-sample histogram route and walks genome windows"*, which is true and is
a statement about **where** something lives. I turned it into a statement about **what it would
cost to get** — and then wrote that cost into a decision paragraph, where a wrong cost is not a
blemish on the prose, it is a wrong answer to the question being asked. The owner was being asked to
choose between three options priced in units I had inferred rather than read.

**The rule.** *Every claim about what an option costs is a claim about code, and it is checked by
opening the code — not by reasoning from the design document's description of where things live.* A
`grep` for the type the estimator takes would have settled it in one call, and the reply asked for a
ruling instead. This is the D-paragraph form of the failure the plan-driven skill already names for
reports: **run the thing and read the number; do not recall it.** In a decision paragraph the cost
*is* the number.

### 2026-08-27 — a failure mode stated five times, in the words of the plan rather than of the code

Reporting a finished seam between the parameter pre-pass and calling, the same wrong mechanism
appeared in the report, in PROJECT_STATUS, in a commit message and in two doc comments:

> ❌ "A read group with a fitted rate and no minted-error total is not refused downstream. It takes
> the defaulted calibration — scale one, every read of the library charged the error floor — and
> the run finishes normally with quietly overconfident reads."

Three errors in one sentence. `RunParameters::assemble` **does** refuse it, and had done so since
before the branch — its own assertion says a read group has a fitted rate and a minted total or
neither. *Scale one* and *the error floor* are mutually exclusive: scale one means the qualities
are used as reported; the floor is what a scale of **zero** does. And the doc comment carrying the
claim contradicted itself four lines later.

> ✅ "A map that never arrives is refused: assembly requires a rate and a total or neither, so an
> empty map stops the run naming the first read group. **What survives all of that is a map with
> the right keys and the wrong numbers in them** — another read group's total under this one's
> identifier — which moves every scale it touches and looks exactly like a correct map."

And the same day, in the same work:

> ❌ "a list handed in permuted gives every sample a coefficient and a contamination fraction, just
> not its own"

Wrong twice. Contamination is looked up by the sample name the run's own table gives that position,
so it cannot be permuted at all; and a permuted list is *refused*, because the sample then carries
its neighbour's read-group identifiers and the ownership check fires.

Two rules, and the first is why five copies existed:

1. **A failure mode inherited from a plan is a claim, not a premise.** Both sentences came from the
   plan's own wording and were repeated as fact without being run against the code. The plan is
   written before the code and is the *least* reliable source for what the code does. **Check every
   "what happens if this is wrong" against the function that would handle it, and check it once —
   before it is copied into a doc comment, a commit message and a status entry.**
2. **"It fails silently" is a claim about a specific line refusing to fire.** Name that line. Both
   errors above dissolve on one reading of the assertion that was five lines from the code being
   described.

**What went right, and it is the cheap habit worth keeping:** four of the eleven wrong claims in
that work were caught by re-reading the report's own sentences against the code *before* the
reviews reported — the caller count, the doc-link provenance, two footprint ratios on different
bases. That pass costs minutes. The reviews then found seven more, and corrected one of the four
again.

---

### 2026-09-06 — a caveat on the owner's proposal, framed as a heading that read as a rejection

The owner proposed one thing (use the psp record head's `reads_compared_with_reference` as the
paralog filter's depth). The reply recommended exactly that, and also flagged one caveat about it.
The caveat was written as a bold heading in the negative, and the owner read the caveat as an
objection to the proposal:

> ❌ "**The head's count is not depth.** If you were thinking of `reads_compared_with_reference`
> — the field in the record head — it sums only *whole*-witness observations…"
>
> Owner, two replies later: *"But this is what I was proposing and you objected to it, right? Have
> you changed your mind or am I not understanding something?"*

> ✅ "**Use the head's count, with one thing to know about it:** it sums only whole-witness
> observations, so at a locus spanning more than one base it sits below the depth."

The recommendation to use the field was in the same reply, four paragraphs down, and the owner had
already read past the heading by then. One rule:

**A caveat about a thing you are recommending must be introduced as a caveat, not as a negation of
the thing.** A heading is read as the paragraph's verdict, so a heading in the form *"X is not Y"*
over a paragraph whose conclusion is *"use X anyway"* inverts what the paragraph says. Put the
verdict in the heading and the qualification in the body — never the other way round. The cost is
not a wasted paragraph: it is that the owner then cannot tell a later agreement from a reversal,
and has to spend a message asking which it was.

### 2026-09-07 — a decision handed over with none of what it needed

Reporting the end of a plan milestone, a decision paragraph was written as:

> ❌ "A CRAM slice whose records span several contigs would now panic… In
> `vendor/noodles-cram/src/io/reader/container/slice.rs:291`, a slice whose
> reference context `is_many()` resolves each mapped record's own contig through
> the repository — `get_record_reference_sequence`, which ends in
> `.expect("invalid reference sequence name")`."
>
> Owner: *"I don't understand what you're saying, you're writting is bad and it
> is lacking context."*

Every noun in it — *slice*, *reference context*, *repository*, the function name,
the file and line — came out of a code reading the owner never saw. The reply
then asked them to choose between refusing such a file and building a new decode
path for it, which is a choice about **what the caller can read**, presented in
the vocabulary of the library's internals.

What was missing was not shorter words. It was the four facts that make the
question a question at all, none of which appeared:

1. a CRAM stores a read as its *differences from the reference*, so rebuilding
   one needs the reference bases under it;
2. reads are stored in blocks, and a block's header normally names the one
   stretch of one chromosome its reads cover — which is the whole of what this
   branch changed;
3. a block holding reads from **two** chromosomes has no such stretch to name;
4. so that block, and only that block, has nothing to fetch.

With those, the owner answered in one sentence and was right — *"we might find
crams in which a block has reads from two chromosomes, that span the boundary…
we could decompress those twice"* — and their answer was better than either
option offered. **The options were bad because the context was missing**, not
merely hard to read: a reader given (1)–(4) can see the third way, and a reader
given a stack trace cannot.

> ✅ "A CRAM does not store a read's bases; it stores how that read differs from
> the reference… Reads are stored in blocks of about ten thousand, and a block's
> header says which chromosome and which stretch, about 9 kb, so we fetch that
> and nothing else. **Your case is exactly the one that has no such header**: a
> block holding reads from two chromosomes cannot name one stretch, so it names
> none, and the decoder falls back to asking for whole chromosomes."

**The check this adds to the pass before sending.** For a **D** paragraph, the
noun test is not enough — every noun can be plain English and the question still
be unanswerable. Ask instead: *what would the reader have to already know to
invent a third option?* Write that down first. If it is not in the reply, the
options are decoration and the decision is really still yours.

### 2026-12-07 — evidence summarised in terms the reader had never been given

Explaining where a few minority-allele reads in a tomato plant's homozygous block come from, the
reply compressed three pieces of evidence into shorthand:

> ❌ "About two-thirds is in the genome, not the library. On your six resequenced accessions, 64 in
> 100 of these calls appear in both libraries. … The minority reads carry a real haplotype, and the
> allele that is common in the rest of the cohort."

The owner: *"'About two-thirds is in the genome, not the library' — this sentence does not even make
sense. … I don't have six resequenced accessions, I have thousands, so you should say which. … which
minority? They're a minority compared with what. You're being completely cryptic and that is a huge
problem for our work, in fact it is most of the time the limiting factor."*

Three separate failures: a conclusion stated as if self-evident ("in the genome, not the library");
a subset named as if the reader knew it ("your six resequenced accessions" — six of thousands,
unnamed); and a relational word with no reference point ("minority" of what).

> ✅ "Take a plant inside one of its homozygous blocks. At some sites most of its reads show one
> allele, say `A`, and a few show `G`. … Six accessions in the 63-run tomato test cohort have two
> sequencing runs each: SRS3394549, SRS3394641, SRS3394687, SRS3394688, SRS3394689 and SRS3394712.
> At 276 sites where the second run also has reads, the second run also shows `G` at 162; a real
> heterozygote would give about 249, `G` present only in the first run about 9."

**The check this adds:** every subset gets named or counted out of its whole ("6 of the 63 runs in
the test cohort"), every relative word gets its comparison ("a few reads, against most of the
plant's reads"), and every conclusion is preceded by the comparison that produced it, never stated
on its own.
