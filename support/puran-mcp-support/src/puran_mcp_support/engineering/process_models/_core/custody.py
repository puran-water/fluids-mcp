from __future__ import annotations
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Iterable, Mapping, Protocol, Sequence
from .parameters import ParameterSet, ParameterTier
HOUSE_PROJECT_REF = 'house-process-library'
PROJECT_SCOPE_SEPARATOR = '@@'
DESIGN_TIERS = frozenset({ParameterTier.HOUSE_DEFAULT, ParameterTier.HOUSE_RULED})
_DESIGN_REFUSAL_REASON = {ParameterTier.SITE_CALIBRATED: "one asset's calibration belongs to that site's twin; fleet evidence reaches design only as a family prior the owner has ruled (house_ruled)", ParameterTier.FAMILY_PRIOR_CANDIDATE: 'a candidate standard is put to the owner (priors.ruling_proposal), never read by a design: required is ours', ParameterTier.CATALOG: 'vendor catalog data is an input to a house default, not one', ParameterTier.VENDOR_PROJECTION_FIT: "a fit to a vendor's projection software is an input to a house default, not one, until the house adopts it"}

class ParameterCustodyError(ValueError):
    """A parameter set used, stored or asked for outside its custody."""

class TierRefusal(ParameterCustodyError):
    """A set of a tier the reader may not use."""

class DesignTierRefusal(TierRefusal):
    """A design offered anything but a house_default or house_ruled set."""

class NoParameterSet(LookupError):
    """No current set of the asked tier exists: the caller keeps its own (code) path and says so."""

def custody_scope(ps: ParameterSet) -> dict[str, str]:
    """The supersession key of a set, as the ``scope_refs`` of its row."""
    if not (ps.subject or '').strip():
        raise ParameterCustodyError(f'a stored {ps.model_key} set names its subject (the element, product or feed the values describe): it is part of the custody key')
    scope = {'model_key': ps.model_key, 'subject': ps.subject.strip(), 'tier': ps.tier.value}
    if ps.tier is ParameterTier.SITE_CALIBRATED:
        scope['asset_uid'] = ps.asset_uid
        scope['site'] = ps.site
    return scope

def project_scoped_subject(subject: str | None, project_ref: str) -> str:
    """The subject of a set one project's ruling scopes to it: '<subject>@@<project_ref>'."""
    subject = (subject or '').strip()
    if not subject or PROJECT_SCOPE_SEPARATOR in subject:
        raise ParameterCustodyError(f'a project-scoped set scopes a plain subject, not {subject!r}')
    return f'{subject}{PROJECT_SCOPE_SEPARATOR}{project_ref}'

def project_scope_of(ps: ParameterSet) -> str | None:
    """The project a project-ruled house_ruled set is scoped to (its settings.project_ref, which its subject's
    '@@<project>' must name), else None. Refuses a set whose subject and settings disagree."""
    subject = (ps.subject or '').strip()
    _, sep, named = subject.rpartition(PROJECT_SCOPE_SEPARATOR)
    stated = ps.settings.get('project_ref')
    if not sep and stated is None:
        return None
    if ps.tier is not ParameterTier.HOUSE_RULED:
        raise ParameterCustodyError(f'only a project-ruled house_ruled set is project-scoped; {ps.model_key} [{subject}] is {ps.tier.value}')
    if not sep or not named or stated != named or (not str(ps.settings.get('rated_assets') or '').strip()):
        raise ParameterCustodyError(f"{ps.model_key} [{subject}]: a project-scoped set names its project in its subject ('<subject>@@<project>') and its settings (project_ref, rated_assets) alike; settings.project_ref is {stated!r}")
    return named

def project_ref_for(ps: ParameterSet) -> str:
    """A site set lives under its site's project, a project-ruled set under its project; every other tier under the
    house project."""
    if ps.tier is ParameterTier.SITE_CALIBRATED:
        return ps.site
    return project_scope_of(ps) or HOUSE_PROJECT_REF

def persistence_boundary(content: Mapping[str, Any], *, project_ref: str, scope_refs: Mapping[str, Any] | None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Validate a ``process_model_parameter_set`` row at the persistence boundary (both house writers call this).

    Returns the canonical content and the scope_refs carrying the custody key. Refuses a malformed set, a set filed
    under any project but its own, and scope_refs that contradict the content (they would scope supersession to
    somebody else's row)."""
    ps = ParameterSet.model_validate(dict(content))
    scope = custody_scope(ps)
    expected = project_ref_for(ps)
    if project_ref != expected:
        raise ParameterCustodyError(f'a {ps.tier.value} set of {ps.model_key} [{ps.subject}] lives under project {expected!r}, not {project_ref!r}')
    refs = dict(scope_refs or {})
    clash = {k: refs[k] for k in scope if k in refs and str(refs[k]) != scope[k]}
    if clash:
        raise ParameterCustodyError(f"scope_refs {clash} contradict the set's own custody key {scope}")
    refs.update(scope)
    return (ps.model_dump(mode='json'), refs)

@dataclass(frozen=True)
class StoredParameterSet:
    parameter_set: ParameterSet
    project_ref: str
    content_hash: str
    is_current: bool
    artifact_id: str | None = None
    created_at: datetime | None = None

class ParameterStore(Protocol):

    def candidates(self, *, model_key: str, tiers: Iterable[ParameterTier], subject: str | None=None, asset_uid: str | None=None, project_ref: str | None=None, include_history: bool=False) -> list[StoredParameterSet]:
        ...

    def put(self, ps: ParameterSet, *, audit_user_id: str, audit_reason: str) -> StoredParameterSet:
        ...

def _require_audit(audit_user_id: str, audit_reason: str) -> None:
    if not (audit_user_id or '').strip() or not (audit_reason or '').strip():
        raise ParameterCustodyError('a parameter-set write carries its audit context (audit_user_id, audit_reason)')

@dataclass
class MemoryParameterStore:
    """The same custody semantics in memory: tests, dry runs, and the code-resident register."""
    rows: list[StoredParameterSet] = field(default_factory=list)

    def put(self, ps: ParameterSet, *, audit_user_id: str='memory', audit_reason: str='memory store') -> StoredParameterSet:
        _require_audit(audit_user_id, audit_reason)
        project = project_ref_for(ps)
        content, scope = persistence_boundary(ps.model_dump(mode='json'), project_ref=project, scope_refs=None)
        self.rows = [StoredParameterSet(r.parameter_set, r.project_ref, r.content_hash, False, r.artifact_id, r.created_at) if r.is_current and r.project_ref == project and (custody_scope(r.parameter_set) == scope) else r for r in self.rows]
        stored = StoredParameterSet(ParameterSet.model_validate(content), project, ps.set_hash(), True, f'memory-{len(self.rows) + 1}', datetime.now(timezone.utc))
        self.rows.append(stored)
        return stored

    def candidates(self, *, model_key: str, tiers: Iterable[ParameterTier], subject: str | None=None, asset_uid: str | None=None, project_ref: str | None=None, include_history: bool=False) -> list[StoredParameterSet]:
        tiers = frozenset(tiers)
        out = [r for r in self.rows if r.parameter_set.model_key == model_key and r.parameter_set.tier in tiers and (subject is None or r.parameter_set.subject == subject) and (asset_uid is None or r.parameter_set.asset_uid == asset_uid) and (project_ref is None or r.project_ref == project_ref) and (include_history or r.is_current)]
        return sorted(out, key=lambda r: r.created_at or datetime.min.replace(tzinfo=timezone.utc), reverse=True)

def admit_for_design(ps: ParameterSet, *, model_key: str | None=None) -> ParameterSet:
    """A design reads house_default or house_ruled only."""
    if ps.tier not in DESIGN_TIERS:
        raise DesignTierRefusal(f'a design reads house_default or house_ruled parameters only; {ps.model_key} [{ps.subject}] is {ps.tier.value}: {_DESIGN_REFUSAL_REASON[ps.tier]}')
    if model_key is not None and ps.model_key != model_key:
        raise ParameterCustodyError(f'asked for {model_key}, offered {ps.model_key}')
    return ps

def _single(rows: Sequence[StoredParameterSet], what: str) -> StoredParameterSet | None:
    if len(rows) > 1:
        raise ParameterCustodyError(f'{len(rows)} current sets for {what}: a duplicate is_current to repair')
    return rows[0] if rows else None

def design_parameter_set(store: ParameterStore, *, model_key: str, subject: str) -> StoredParameterSet:
    """The set a design reads: the current house_ruled set, else the current house_default set.

    A subject '<subject>@@<project>/<asset>' asks for the set that project's ruling scoped to it, for the asset the
    design rates (priors.SITE_CALIBRATION_PROJECT_PROMOTION_RULE): read from that project's house_ruled rows alone,
    never the house library's, and refused for an asset the ruling does not rate; a plain subject reads the house
    library alone, so it never reaches a project-scoped set.

    Raises :class:`NoParameterSet` when there is neither (the design keeps its code path), and
    :class:`DesignTierRefusal` when the store offers any other tier."""
    plain, sep, designed = subject.rpartition(PROJECT_SCOPE_SEPARATOR)
    if sep:
        project, _, asset = designed.partition('/')
        if not (project and asset):
            raise ParameterCustodyError(f"{model_key} [{subject}]: a project-scoped set is read for the asset a design rates, named '<subject>@@<project>/<asset>' (priors.SITE_CALIBRATION_PROJECT_PROMOTION_RULE)")
        scoped = project_scoped_subject(plain, project)
        rows = store.candidates(model_key=model_key, tiers={ParameterTier.HOUSE_RULED}, subject=scoped, project_ref=project)
        for row in rows:
            admit_for_design(row.parameter_set, model_key=model_key)
            if row.project_ref != project or project_scope_of(row.parameter_set) != project:
                raise ParameterCustodyError(f'{model_key} [{scoped}]: a set filed under {row.project_ref!r} scoped to {project_scope_of(row.parameter_set)!r} offered for project {project!r}')
        chosen = _single([r for r in rows if r.is_current and r.parameter_set.subject == scoped], f'{model_key} [{scoped}] house_ruled')
        if chosen is None:
            raise NoParameterSet(f"no house_ruled set of {model_key} [{scoped}]: that project's own ruling promotes one (priors.promote_by_ruling, project_ruling)")
        rated = str(chosen.parameter_set.settings.get('rated_assets') or '').split(',')
        if designed not in rated:
            raise ParameterCustodyError(f'{model_key} [{scoped}] rates {rated} only (its ruling {chosen.parameter_set.settings.get('project_ruling')}); {designed} is not one')
        return chosen
    rows = store.candidates(model_key=model_key, tiers=DESIGN_TIERS, subject=subject, project_ref=HOUSE_PROJECT_REF)
    for row in rows:
        admit_for_design(row.parameter_set, model_key=model_key)
        if project_scope_of(row.parameter_set) is not None:
            raise ParameterCustodyError(f'{model_key} [{row.parameter_set.subject}]: a project-scoped set filed under the house library')
    current = [r for r in rows if r.is_current and r.parameter_set.subject == subject]
    for tier in (ParameterTier.HOUSE_RULED, ParameterTier.HOUSE_DEFAULT):
        chosen = _single([r for r in current if r.parameter_set.tier is tier], f'{model_key} [{subject}] {tier.value}')
        if chosen is not None:
            return chosen
    raise NoParameterSet(f'no house_ruled or house_default set of {model_key} [{subject}]')
