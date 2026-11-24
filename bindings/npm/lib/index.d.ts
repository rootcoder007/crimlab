// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
/** A result as JSON.parse gives it. */
export type Json = null | boolean | number | string | Json[] | { [k: string]: Json };
/** Runs the function `name` (its R name) on its named arguments, JavaScript functions among them called back with their arguments as JSON.parse gives them; throws an Error with the reason when it refuses them (the failure of a function given, its cause). */
export function jrun(name: string, args?: Record<string, unknown> | string): Json;
/** Thrown by a function given to a call (abcbf, optbs, rul, valrules): stops the call, which throws it again. */
export class Stop extends Error {}
/** The functions and their argument names ("?" marks an optional one). */
export function jfns(): Record<string, string[]>;
/** Every function as a method, by its R name. */
declare const crimlab: Readonly<Record<string, (args?: Record<string, unknown> | string) => Json>>;
export default crimlab;
