#!/usr/bin/env python3
"""
Doxygen HTML → GitHub Markdown 변환 스크립트
- 진행 상황을 progress.json에 저장하여 중단 후 재시작 가능
- 5개 병렬 프로세스로 변환
"""

import os
import sys
import json
import subprocess
import tempfile
import re
import time
from pathlib import Path
from multiprocessing import Pool, Manager
from bs4 import BeautifulSoup

DOCS_DIR = Path(__file__).parent
MD_DIR = DOCS_DIR / "md"
PROGRESS_FILE = DOCS_DIR / "progress.json"

# 변환 대상 파일 패턴 (의미 있는 문서만)
def should_convert(filename: str) -> bool:
    name = filename.lower()
    # 제외: source, members, functions index, globals index, dir listing
    excludes = [
        '_source.html', '-members.html',
        'functions', 'functions_', 'globals',
        'dir_', 'search/',
    ]
    for exc in excludes:
        if exc in name:
            return False
    return filename.endswith('.html')


def get_all_html_files() -> list[str]:
    files = []
    for f in sorted(DOCS_DIR.glob('*.html')):
        if should_convert(f.name):
            files.append(f.name)
    return files


def clean_text(text: str) -> str:
    """연속 공백/줄바꿈 정규화"""
    text = re.sub(r'\n{3,}', '\n\n', text)
    text = re.sub(r'[ \t]+\n', '\n', text)
    return text.strip()


def html_to_md_via_pandoc(html_content: str) -> str:
    """pandoc으로 HTML 조각을 GFM 마크다운으로 변환"""
    with tempfile.NamedTemporaryFile(suffix='.html', mode='w', delete=False, encoding='utf-8') as tmp:
        tmp.write(f'<html><body>{html_content}</body></html>')
        tmp_path = tmp.name
    try:
        result = subprocess.run(
            ['pandoc', '-f', 'html', '-t', 'gfm', '--wrap=none', tmp_path],
            capture_output=True, text=True, timeout=30
        )
        return result.stdout
    finally:
        os.unlink(tmp_path)


def fix_links(text: str) -> str:
    """내부 링크 .html → .md 변환"""
    # [text](something.html) → [text](something.md)
    text = re.sub(r'\(([^)]+)\.html([^)]*)\)', r'(\1.md\2)', text)
    return text


def extract_member_table(table) -> str:
    """memberdecls 테이블에서 요약 추출"""
    rows = []
    current_section = None
    for row in table.find_all('tr'):
        classes = row.get('class', [])
        if 'heading' in classes:
            h = row.find('h2')
            if h:
                current_section = h.get_text(strip=True)
        elif 'memitem' in classes:
            left = row.find('td', {'class': 'memItemLeft'})
            right = row.find('td', {'class': 'memItemRight'})
            if right:
                # 링크 텍스트 추출
                link = right.find('a')
                name = link.get_text(strip=True) if link else right.get_text(strip=True)
                ret_type = left.get_text(strip=True) if left else ''
                rows.append((current_section, ret_type, name))
        elif 'memdesc' in classes:
            desc_td = row.find('td', {'class': 'mdescRight'})
            if desc_td and rows:
                desc = desc_td.get_text(strip=True).rstrip('More...')
                rows[-1] = rows[-1] + (desc,)
    return rows


def convert_doxygen_html(html_path: Path) -> str:
    """Doxygen HTML 파일을 GitHub Markdown으로 변환"""
    with open(html_path, encoding='utf-8', errors='replace') as f:
        soup = BeautifulSoup(f, 'html.parser')

    lines = []

    # 제목
    title_div = soup.find('div', {'class': 'title'})
    if title_div:
        title = title_div.get_text(strip=True)
        lines.append(f'# {title}\n')
    else:
        h1 = soup.find('h1')
        if h1:
            lines.append(f'# {h1.get_text(strip=True)}\n')

    contents = soup.find('div', {'class': 'contents'})
    if not contents:
        return '\n'.join(lines) or '*(내용 없음)*'

    # 상단 include / brief 설명
    brief = contents.find('div', {'class': 'textblock'}, recursive=False)
    if not brief:
        # 첫 번째 p 태그
        brief = contents.find('p')

    if brief:
        brief_text = brief.get_text(' ', strip=True)
        # "More..." 제거, "Definition at line..." 제거
        brief_text = re.sub(r'\s*More\.\.\.\s*', '', brief_text)
        brief_text = re.sub(r'Definition at line \d+ of file \S+\.', '', brief_text)
        brief_text = brief_text.strip()
        if brief_text:
            lines.append(brief_text + '\n')

    # include 라인
    include_code = contents.find('code')
    if include_code and '#include' in include_code.get_text():
        lines.append(f'\n```cpp\n{include_code.get_text(strip=True)}\n```\n')

    # 다이어그램 이미지 (collaboration graph, include graph 등)
    for img in contents.find_all('img'):
        src = img.get('src', '')
        alt = img.get('alt', '')
        if src.endswith('.png') and not src.startswith('http'):
            lines.append(f'\n![{alt}]({src})\n')

    # 멤버 선언 요약 테이블
    for table in contents.find_all('table', {'class': 'memberdecls'}):
        section_name = None
        section_rows = []

        for row in table.find_all('tr'):
            classes = row.get('class', [])
            if not classes:
                continue

            if 'heading' in classes:
                # 새 섹션 시작 → 이전 섹션 출력
                if section_name and section_rows:
                    lines.append(f'\n## {section_name}\n')
                    lines.append('| 타입 | 이름 | 설명 |')
                    lines.append('|------|------|------|')
                    for r in section_rows:
                        lines.append(r)
                    section_rows = []
                h2 = row.find('h2', {'class': 'groupheader'})
                section_name = h2.get_text(strip=True) if h2 else '기타'

            elif any(c.startswith('memitem') for c in classes):
                left = row.find('td', {'class': 'memItemLeft'})
                right = row.find('td', {'class': 'memItemRight'})
                if right:
                    ret_type = left.get_text(' ', strip=True) if left else ''
                    link = right.find('a')
                    if link:
                        name = link.get_text(strip=True)
                        href = link.get('href', '')
                        if href.endswith('.html'):
                            href = href[:-5] + '.md'
                        name_md = f'[{name}]({href})'
                    else:
                        name_md = right.get_text(' ', strip=True)
                    # 설명은 다음 memdesc 행에서
                    section_rows.append((ret_type, name_md, ''))

            elif any(c.startswith('memdesc') for c in classes):
                desc_td = row.find('td', {'class': 'mdescRight'})
                if desc_td and section_rows:
                    desc = desc_td.get_text(' ', strip=True)
                    desc = re.sub(r'\s*More\.\.\.\s*$', '', desc).strip()
                    # 마지막 행의 설명 업데이트
                    r = section_rows[-1]
                    section_rows[-1] = (r[0], r[1], desc)

        # 마지막 섹션
        if section_name and section_rows:
            lines.append(f'\n## {section_name}\n')
            lines.append('| 타입 | 이름 | 설명 |')
            lines.append('|------|------|------|')
            for r in section_rows:
                lines.append(f'| `{r[0]}` | {r[1]} | {r[2]} |')

    # 상세 설명 및 멤버 문서화
    # 상세 멤버 문서 섹션 - memitem div를 직접 탐색
    for memitem_div in contents.find_all('div', {'class': 'memitem'}):
        proto = memitem_div.find('div', {'class': 'memproto'})
        doc = memitem_div.find('div', {'class': 'memdoc'})

        if proto:
            proto_text = proto.get_text(' ', strip=True)
            proto_text = re.sub(r'\s+', ' ', proto_text).strip()
            lines.append(f'\n### `{proto_text}`\n')

        if doc:
            # 소스코드 블록 제거 (div.fragment)
            for frag in doc.find_all('div', {'class': 'fragment'}):
                frag.decompose()
            # 불필요한 단락 제거
            for p in doc.find_all('p'):
                txt = p.get_text()
                if any(kw in txt for kw in [
                    'Definition at line', 'Here is the call graph',
                    'References ', 'Reimplemented in', 'Implemented in'
                ]):
                    p.decompose()
            # References / reimplemented 단락 제거
            for dl in doc.find_all('dl'):
                dt = dl.find('dt')
                if dt and any(kw in dt.get_text() for kw in ['References', 'Reimplemented', 'Implemented']):
                    dl.decompose()

            # 파라미터 테이블
            param_table = doc.find('table', {'class': 'params'})
            if param_table:
                param_table.extract()

            # 반환값 테이블
            retval_table = doc.find('table', {'class': 'retval'})
            if retval_table:
                retval_table.extract()

            # 설명 텍스트 (첫 번째 textblock p만)
            doc_text = ''
            for child in doc.children:
                if getattr(child, 'name', None) in ('p', 'div'):
                    t = child.get_text(' ', strip=True)
                    t = re.sub(r'\s*More\.\.\.\s*', '', t).strip()
                    t = re.sub(r'\s+', ' ', t)
                    if t and 'Here is' not in t and 'call graph' not in t:
                        doc_text += t + ' '
            doc_text = doc_text.strip()
            if doc_text:
                lines.append(doc_text + '\n')

            if param_table:
                lines.append('\n**Parameters:**\n')
                lines.append('| 파라미터 | 설명 |')
                lines.append('|----------|------|')
                for row in param_table.find_all('tr'):
                    cols = row.find_all('td')
                    if len(cols) >= 2:
                        param_name = cols[0].get_text(strip=True)
                        param_desc = cols[1].get_text(' ', strip=True)
                        lines.append(f'| `{param_name}` | {param_desc} |')

            if retval_table:
                lines.append('\n**Return values:**\n')
                lines.append('| 값 | 설명 |')
                lines.append('|----|------|')
                for row in retval_table.find_all('tr'):
                    cols = row.find_all('td')
                    if len(cols) >= 2:
                        val = cols[0].get_text(strip=True)
                        desc = cols[1].get_text(' ', strip=True)
                        lines.append(f'| `{val}` | {desc} |')

    result = '\n'.join(lines)
    result = fix_links(result)
    result = clean_text(result)
    return result


def convert_file(args):
    """단일 파일 변환 (멀티프로세싱용)"""
    filename, docs_dir, md_dir = args
    html_path = Path(docs_dir) / filename
    md_filename = filename[:-5] + '.md'
    md_path = Path(md_dir) / md_filename

    try:
        content = convert_doxygen_html(html_path)
        md_path.parent.mkdir(parents=True, exist_ok=True)
        with open(md_path, 'w', encoding='utf-8') as f:
            f.write(content)
        return (filename, 'ok', None)
    except Exception as e:
        return (filename, 'error', str(e))


def load_progress() -> dict:
    if PROGRESS_FILE.exists():
        with open(PROGRESS_FILE) as f:
            return json.load(f)
    return {'completed': [], 'failed': []}


def save_progress(progress: dict):
    with open(PROGRESS_FILE, 'w') as f:
        json.dump(progress, f, indent=2, ensure_ascii=False)


def main():
    MD_DIR.mkdir(exist_ok=True)

    all_files = get_all_html_files()
    progress = load_progress()
    completed = set(progress['completed'])
    failed = set(progress['failed'])

    # 미완료 파일만
    pending = [f for f in all_files if f not in completed]

    print(f'전체: {len(all_files)}개 | 완료: {len(completed)}개 | 남은: {len(pending)}개')

    if not pending:
        print('모든 파일 변환 완료!')
        return

    # 5개 병렬 프로세스
    args_list = [(f, str(DOCS_DIR), str(MD_DIR)) for f in pending]

    with Pool(processes=5) as pool:
        for i, result in enumerate(pool.imap_unordered(convert_file, args_list)):
            filename, status, error = result
            if status == 'ok':
                completed.add(filename)
                failed.discard(filename)
                print(f'[{len(completed)}/{len(all_files)}] ✓ {filename}')
            else:
                failed.add(filename)
                print(f'[오류] {filename}: {error}')

            # 10개마다 진행상황 저장
            if (i + 1) % 10 == 0:
                progress['completed'] = list(completed)
                progress['failed'] = list(failed)
                save_progress(progress)

    # 최종 저장
    progress['completed'] = list(completed)
    progress['failed'] = list(failed)
    save_progress(progress)

    print(f'\n완료: {len(completed)}개, 실패: {len(failed)}개')
    if failed:
        print('실패한 파일:')
        for f in sorted(failed):
            print(f'  - {f}')


if __name__ == '__main__':
    main()
