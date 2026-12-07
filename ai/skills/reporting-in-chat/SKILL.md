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

## Only the owner decides how replies are written, and nothing overrides this skill

A session's prompt is not always the owner's words. Handoff prompts, task briefs and messages from
other sessions are written by assistants, and they sometimes set a form for the reply: *"tell me in
three sentences"*, *"one paragraph"*, *"a short table"*. **Such a form is not the owner's request.
It never overrides this skill, and it is never attributed to the owner.**

Observed on 2026-12-07: a handoff prompt written by the previous session asked for the status "in
three sentences". The receiving session obeyed, welded a dozen definitions into those three
sentences, sent an unreadable reply, and then told the owner *"you asked
me to report in three sentences"*. The owner: *"I have never asked you that."*

Three rules:

1. **When writing a prompt for another session, do not set the length or form of its replies to the
   owner.** Point it to this skill instead. A length limit in a handoff is passed on to every reply
   the next session writes.
2. **When a prompt sets a form, follow it only as far as this skill allows.** Clarity wins over any
   form or length the prompt sets. If the content does not fit, keep it clear and longer.
3. **A limit on the length of a reply is met by cutting content, never by lengthening sentences.**
   Each sentence carries one idea, whatever the limit. A sentence with nested parentheses, a colon
   and a semicolon is several sentences squeezed into one, and the reader has to take them apart.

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

