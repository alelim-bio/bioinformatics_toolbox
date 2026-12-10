import io

import uniprot_download as ud


class FakeResponse:
    def __init__(self, text, headers):
        self.text = text
        self.headers = headers

    def raise_for_status(self):
        pass


class FakeSession:
    """Serves pages in order and records the URLs it was asked for."""

    def __init__(self, pages):
        self.pages = list(pages)
        self.urls = []

    def get(self, url, params=None, timeout=None):
        self.urls.append(url)
        return self.pages.pop(0)


def test_next_link():
    header = '<https://rest.uniprot.org/uniprotkb/search?cursor=abc&size=500>; rel="next"'
    assert ud.next_link({"Link": header}).endswith("cursor=abc&size=500")
    assert ud.next_link({}) is None


def test_fasta_pages_are_concatenated():
    session = FakeSession(
        [
            FakeResponse(
                ">sp|A\nMK\n>sp|B\nMA\n",
                {"x-total-results": "3", "Link": '<https://n/2>; rel="next"'},
            ),
            FakeResponse(">sp|C\nMV\n", {"x-total-results": "3"}),
        ]
    )
    out = io.StringIO()
    assert ud.download(session, "q", "fasta", out, progress=False) == 3
    assert out.getvalue().count(">") == 3
    assert session.urls == [ud.SEARCH_URL, "https://n/2"]


def test_tsv_header_written_once():
    session = FakeSession(
        [
            FakeResponse("Entry\tLength\nA\t10\n", {"Link": '<https://n/2>; rel="next"'}),
            FakeResponse("Entry\tLength\nB\t20\n", {}),
        ]
    )
    out = io.StringIO()
    assert ud.download(session, "q", "tsv", out, progress=False) == 2
    assert out.getvalue() == "Entry\tLength\nA\t10\nB\t20\n"
