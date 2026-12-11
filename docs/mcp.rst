Using OTTER with AI Agents (MCP)
================================

OTTER can be queried directly by AI agents such as Claude and Codex through the
Model Context Protocol (MCP). Once connected, you can ask your agent questions
about OTTER in plain English and it will run the queries for you.

What is MCP?
------------

The `Model Context Protocol <https://modelcontextprotocol.io>`_ is an open
standard for connecting AI agents to external data and tools. An MCP server
describes a set of *tools* (what each does and which arguments it takes), and
the agent decides which tools to call to answer your question. OTTER runs a
public, read-only MCP server at::

   https://otter.idies.jhu.edu/mcp

Why use it?
^^^^^^^^^^^

* **Ask in plain English.** No need to learn the Python API or AQL. A question
  like "give me all TDEs closer than redshift 0.1" is turned into the right
  query by the agent.
* **Live data.** The agent queries the OTTER database itself rather than
  relying on what it remembers, so answers reflect the current catalog.
* **Cleaned photometry.** Light curves come back unit-converted and corrected
  for Milky Way extinction (the same cleaning as
  :code:`Transient.clean_photometry`), with a link to download the full table
  as a CSV.
* **Works with your workflow.** In coding agents like Claude Code and Codex,
  the agent can take the results straight into a script, a plot, or a
  notebook in your project.
* **Nothing to install.** It is a remote server: you only register its URL
  with your agent.

Adding OTTER to Claude
----------------------

Claude Code
^^^^^^^^^^^

Run this once in a terminal:

.. code-block:: bash

   claude mcp add --transport http --scope user otter https://otter.idies.jhu.edu/mcp

:code:`--scope user` makes OTTER available in all of your projects. To share it
with collaborators on one project instead, use :code:`--scope project`, which
writes a :code:`.mcp.json` file you can commit:

.. code-block:: json

   {
     "mcpServers": {
       "otter": {
         "type": "http",
         "url": "https://otter.idies.jhu.edu/mcp"
       }
     }
   }

Start Claude Code and type :code:`/mcp` to check that :code:`otter` is
connected.

Claude Desktop and claude.ai
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

1. Open **Settings → Connectors** and choose **Add custom connector**.
2. Name it :code:`OTTER` and enter the URL
   :code:`https://otter.idies.jhu.edu/mcp`. No authentication is needed.
3. In a new chat, make sure the OTTER connector is enabled in the tools menu.

Adding OTTER to Codex
---------------------

Run this once in a terminal:

.. code-block:: bash

   codex mcp add otter --url https://otter.idies.jhu.edu/mcp

or add the following to :code:`~/.codex/config.toml` by hand:

.. code-block:: toml

   [mcp_servers.otter]
   url = "https://otter.idies.jhu.edu/mcp"

The Codex CLI, IDE extension and app all read this file. In the Codex CLI, type
:code:`/mcp` to check that :code:`otter` is listed.

Example questions
-----------------

Once connected, try asking:

* "Give me all TDEs closer than redshift 0.1"
* "Give me all UV/optical/IR data from OTTER on spectroscopically classified TDEs"
* "What are the TDEs with known discovery dates and redshifts? Give me all of their radio data"
* "Give me all SNe in OTTER that can be followed up with the VLA based on their declination"
* "Give me all SNe with a peak magnitude brighter than 19"
* "Give me all TDEs with UV data"

Available tools
---------------

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Tool
     - What it does
   * - :code:`search_transients`
     - Find transients by name, cone search, classification, redshift,
       declination, spectroscopic classification, which wavelength regimes
       have data (radio, UV/optical/IR, X-ray, or UV, optical and IR
       separately), and whether the discovery date or redshift is known.
       Returns coordinates, redshift, classification, discovery date and a
       link to each object's OTTER page.
   * - :code:`get_photometry`
     - Cleaned, unit-converted photometry for the matching transients in one
       regime. Returns a summary, the first rows of the table, and a link to
       the full table as a CSV (kept for one day).
   * - :code:`find_by_peak_magnitude`
     - Transients whose brightest observed UV/optical/IR magnitude is brighter
       than a cut.
   * - :code:`run_aql`
     - Runs a read-only AQL query, for questions the other tools cannot
       express.

Things to keep in mind
----------------------

* The server is read-only. To add data to OTTER, use the
  `upload form <https://otter.idies.jhu.edu/upload>`_ or the Python API.
* Peak magnitudes are the brightest *observed* point (apparent AB magnitude,
  corrected for Milky Way extinction), not a fit to the light curve, so
  sparsely sampled light curves or single outlying points can affect them.
* Classification matching is by substring: "SN" also matches classes such as
  "SN Ia" and "SN Ic-BL". Ask for a more specific class if needed.
* Large photometry requests (for example every UV/optical/IR point for all
  TDEs) can take a minute or more. Narrowing the question makes it faster.
* As with any AI tool, check the results before using them in a paper. Every
  photometry row includes its original reference: please cite those papers
  along with OTTER.
