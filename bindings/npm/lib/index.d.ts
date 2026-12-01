// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright 2026 Vansh Singh Ruhela (rootcoder007)
import type { Fns } from "./fns.js";
export type { Fns };
/** A result as JSON.parse gives it. */
export type Json = null | boolean | number | string | Json[] | { [k: string]: Json };
/** Runs the function `name` (its R name) on its named arguments, JavaScript functions among them called back with their arguments as JSON.parse gives them; throws an Error with the reason when it refuses them (the failure of a function given, its cause). */
export function jrun(name: string, args?: Record<string, unknown> | string): Json;
/** Thrown by a function given to a call (abcbf, optbs, rul, valrules): stops the call, which throws it again. */
export class Stop extends Error {}
/** The functions and their argument names ("?" marks an optional one). */
export function jfns(): Record<string, string[]>;
/** Every function as a method, by its R name, each documented in fns.d.ts (made from its R help page by dev/rdoc.R). */
declare const crimlab: Readonly<Fns & Record<string, (args?: Record<string, unknown> | string) => Json>>;
export default crimlab;

/** The network clients: they fetch, so their methods return a Promise. */
export const WEB: readonly string[];
/** One request of a network client, as the kernels give it. */
export interface WebReq { url: string; hdr?: Record<string, string>; wait?: number; max?: number; redir?: number; head?: boolean; dest?: string; pause?: number; mask?: string }
/** The answer to one request. */
export interface WebAns { url?: string; code?: number; body?: string; loc?: string; after?: string; err?: string; tmo?: boolean }
/** Runs a network client, fetching its requests with opt.fetch (webfetch() when left out). */
export function jweb(name: string, args?: Record<string, unknown> | string, opt?: { fetch?: (q: WebReq) => Promise<WebAns> }): Promise<Json>;
/** One request fetched with the platform's fetch(). */
export function webfetch(q: WebReq): Promise<WebAns>;
